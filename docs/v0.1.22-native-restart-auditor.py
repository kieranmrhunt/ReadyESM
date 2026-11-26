#!/usr/bin/env python3
"""Independent v3 audit of the sealed January–February restart packet.

The v2 auditor failed on a process-local aerosol write counter. This version
requires the two observed int32 counts exactly and compares everything else.
"""
import argparse
import hashlib
import json
import os
import re
import subprocess
import tomllib
from datetime import datetime, timedelta, timezone
from pathlib import Path

import netCDF4
import numpy as np
import yaml
from numpy import int32

BASE = Path('/work/scratch-nopw2/kieran/readiesm_recovery/v022_native_restart_99b5_codex_v2/work')
RAW_ROOT = Path('/gws/ssde/j25a/ncas_climate/vol1/users/kieran/readiesm')
PACKET = BASE
SOURCE = Path('/work/scratch-nopw2/kieran/readiesm_recovery/v022_native_restart_99b5_barry_v1/source')
COMMIT = '29b5aa20985719461bde114194c431cedba8a800'
TREE = 'e7920fdded879644983c9594683cd55a48372384'
PACKET_MEMBERS = {'README.md', 'external_inputs.sha256', 'seal_gate.py', 'prepare_configs.py', 'verify_config_identity.jl',
                  'run_calendar.slurm', 'run_compare.slurm', 'terminal_audit.slurm',
                  'compare_final_checkpoints.jl', 'exact_physical.jl', 'audit_calendar.py'}
MONTHS = ('1993-01', '1993-02')
SCORED = ('monthly.nc', 'wind.nc', 'toa_monthly.nc', 'eddy_6hourly.nc')
WINDOW = ('monthly.nc', 'wind.nc', 'toa_monthly.nc', 'cloud_profile.nc')
PAIR_KEYS = {'schema', 'source_commit', 'config_identity_sha256', 'iteration',
             'model_sha256', 'month_receipts'}
PHYSICAL_GROUPS = {'atmosphere', 'atmosphere_previous', 'land', 'ocean',
                   'sea_ice', 'direct', 'diffuse'}
# Diagnostic provenance stores clone-local absolute paths for these sealed data inputs.
REPO_PATH_ATTRS = {'era5_pressure_levels_path', 'era5_single_levels_path',
                   'well_mixed_gas_path', 'ozone_path', 'upper_radiative_cap_path',
                   'cmip_aerosol_stratospheric_path', 'cmip_aerosol_background_path',
                   'cmip_aerosol_plumes_path', 'era5_land_state_path',
                   'ocean_initial_condition_directory'}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def read_toml(path):
    with Path(path).open('rb') as stream:
        return tomllib.load(stream)


def manifest(path, root):
    rows = {}
    for line in path.read_text().splitlines():
        match = re.fullmatch(r'([0-9a-f]{64})  (.+)', line)
        require(match is not None, 'invalid manifest line: ' + line)
        digest, raw = match.groups()
        member = Path(raw)
        name = raw.removeprefix('./')
        require(not member.is_absolute() and '..' not in member.parts and
                name not in rows, 'unsafe or duplicate manifest member: ' + raw)
        target = root / member
        require(target.is_file() and not target.is_symlink() and sha(target) == digest,
                'manifest member differs: ' + raw)
        rows[name] = digest
    require(rows, 'empty manifest')
    return rows


def git(repo, *args):
    return subprocess.check_output(['git', '-C', str(repo), *args], text=True).strip()


def slurm_done(job, started_at_utc):
    try:
        started = datetime.strptime(started_at_utc, '%Y-%m-%dT%H:%M:%S').replace(
            tzinfo=timezone.utc)
    except (TypeError, ValueError):
        raise RuntimeError(f'{job}: invalid recorded UTC start time') from None
    before = (started - timedelta(days=1)).strftime('%Y-%m-%dT%H:%M:%S')
    after = (started + timedelta(days=1)).strftime('%Y-%m-%dT%H:%M:%S')
    raw = subprocess.check_output(
        ['sacct', '-X', '-D', '-n', '-P', '-j', job, '-S', before, '-E', after,
         '-o', 'JobID,JobIDRaw,State,ExitCode,Start'],
        text=True, env={**os.environ, 'TZ': 'UTC'})
    matches = []
    for line in raw.splitlines():
        row = line.split('|')
        if len(row) != 5 or row[0] != job or row[1] != job:
            continue
        try:
            slurm_start = datetime.strptime(row[4], '%Y-%m-%dT%H:%M:%S').replace(
                tzinfo=timezone.utc)
        except ValueError:
            continue
        if abs((started - slurm_start).total_seconds()) <= 3600:
            matches.append(row)
    require(len(matches) == 1 and matches[0][2:4] == ['COMPLETED', '0:0'],
            f'{job}: unique date-bound COMPLETED 0:0 Slurm record missing')


def job_result(job, mode, launcher, input_sha):
    work = BASE / job
    require(work.is_dir() and not work.is_symlink(), f'{job}: scratch work missing')
    rows = manifest(work / 'result.sha256', work)
    covered = set()
    for parent, dirs, files in os.walk(work):
        dirs[:] = [name for name in dirs if name not in ('repo', 'depot', 'tmp')]
        covered.update(str((Path(parent) / name).relative_to(work)) for name in files
                       if name != 'result.sha256')
    require(covered == set(rows), f'{job}: result manifest coverage differs')
    require((work / 'submitted_launcher.slurm').read_bytes() ==
            (PACKET / launcher).read_bytes(), f'{job}: submitted launcher differs')
    status = dict(line.split('=', 1) for line in (work / 'status').read_text().splitlines())
    require(status == {'phase': 'complete', 'exit_code': '0', 'job': job, 'mode': mode},
            f'{job}: terminal status differs')
    require((work / 'verdict').read_text() ==
            f'V022_CALENDAR_RESTART_{mode.upper()}_PASS\n', f'{job}: verdict differs')
    receipt = dict(line.split('=', 1) for line in (work / 'receipt').read_text().splitlines())
    slurm_done(job, receipt.get('started_at_utc'))
    require(receipt.get('source_commit') == COMMIT and receipt.get('source_tree') == TREE and
            receipt.get('input_manifest_sha256') == input_sha and
            receipt.get('external_inputs_manifest_sha256') == sha(PACKET / 'external_inputs.sha256') and
            receipt.get('mode') == mode, f'{job}: source receipt differs')
    require(git(work / 'repo', 'rev-parse', 'HEAD') == COMMIT and
            git(work / 'repo', 'rev-parse', 'HEAD^{tree}') == TREE and
            not git(work / 'repo', 'status', '--porcelain', '--untracked-files=all'),
            f'{job}: cloned source differs')
    require('A100' in (work / 'gpu_identity').read_text(), f'{job}: A100 identity missing')
    return work, receipt, rows


def compare_attributes(left, right, label, ignore=(), normalize_repo_paths=None):
    attributes = set(left.ncattrs())
    require(attributes == set(right.ncattrs()),
            f'NetCDF attributes differ: {label}')
    require(set(ignore) <= attributes,
            f'NetCDF allowed timestamp attribute missing: {label}')
    if normalize_repo_paths is not None:
        require(REPO_PATH_ATTRS <= attributes,
                f'NetCDF clone-local input provenance missing: {label}')
        prefixes = tuple(str(Path(root) / 'data') + '/' for root in normalize_repo_paths)
    for name in left.ncattrs():
        if name in ignore:
            continue
        if name == 'cmip_aerosol_validated_writes' and normalize_repo_paths is not None:
            a, b = left.getncattr(name), right.getncattr(name)
            require(type(a) is int32 and type(b) is int32 and
                    (int(a), int(b)) == (1417, 672),
                    f'NetCDF process-local aerosol counter differs: {label}/{name}')
            continue
        if normalize_repo_paths is not None and name in REPO_PATH_ATTRS:
            values = (left.getncattr(name), right.getncattr(name))
            require(all(isinstance(value, str) and value.startswith(prefix)
                        for value, prefix in zip(values, prefixes)),
                    f'NetCDF clone-local input path differs: {label}/{name}')
            relative = tuple(value[len(prefix):] for value, prefix in zip(values, prefixes))
            require(relative[0] == relative[1] and relative[0] and
                    '..' not in Path(relative[0]).parts,
                    f'NetCDF data-relative input path differs: {label}/{name}')
            continue
        a, b = np.asarray(left.getncattr(name)), np.asarray(right.getncattr(name))
        require(a.dtype == b.dtype and a.shape == b.shape and
                np.array_equal(a, b, equal_nan=a.dtype.kind in 'fc'),
                f'NetCDF attribute value differs: {label}/{name}')


def compare_netcdf(left_path, right_path, ignore_global_attrs=(),
                   normalize_repo_paths=None):
    with netCDF4.Dataset(left_path) as left, netCDF4.Dataset(right_path) as right:
        require(left.data_model == right.data_model, 'NetCDF format differs')
        compare_attributes(left, right, str(left_path), ignore=ignore_global_attrs,
                           normalize_repo_paths=normalize_repo_paths)
        require(set(left.variables) == set(right.variables),
                'NetCDF variable set differs')
        require({name: (len(dim), dim.isunlimited()) for name, dim in left.dimensions.items()} ==
                {name: (len(dim), dim.isunlimited()) for name, dim in right.dimensions.items()},
                'NetCDF dimensions differ')
        for name in left.variables:
            a, b = left.variables[name], right.variables[name]
            require(a.dimensions == b.dimensions and a.dtype == b.dtype and
                    a.shape == b.shape, f'NetCDF schema differs: {name}')
            compare_attributes(a, b, f'{left_path}/{name}')
            av, bv = np.ma.asarray(a[...]), np.ma.asarray(b[...])
            mask = np.ma.getmaskarray(av)
            require(np.array_equal(mask, np.ma.getmaskarray(bv)),
                    f'NetCDF mask differs: {name}')
            actual = np.asarray(np.ma.getdata(av))[~mask]
            expected = np.asarray(np.ma.getdata(bv))[~mask]
            both_float = actual.dtype.kind in 'fc' and expected.dtype.kind in 'fc'
            require(np.array_equal(actual, expected, equal_nan=both_float),
                    f'NetCDF values differ: {name}')


def month_receipt(model, month, source):
    path = model / 'months' / month
    record = read_toml(path / 'receipt.toml')
    hours = 744 if month == '1993-01' else 672
    steps = hours * 4
    start = '1993-01-01T00:00:00' if month == '1993-01' else '1993-02-01T00:00:00'
    stop = '1993-02-01T00:00:00' if month == '1993-01' else '1993-03-01T00:00:00'
    require(all(record.get(k) == v for k, v in {
        'schema': 'readyesm_monthly_window_receipt_v2', 'source_commit': source,
        'start': start, 'stop': stop, 'hours': hours, 'steps': steps,
        'stop_iteration': 2976 if month == '1993-01' else 5664}.items()),
        f'{month}: month receipt identity differs')
    for name, key in (('monthly.nc', 'monthly_sha256'), ('wind.nc', 'wind_sha256'),
                      ('toa_monthly.nc', 'toa_sha256'),
                      ('cloud_profile.nc', 'cloud_profile_sha256')):
        require(sha(path / name) == record.get(key), f'{month}/{name}: digest differs')
    return sha(path / 'receipt.toml')


def inventory(model):
    record = read_toml(model / 'months/windows.toml')
    require(set(record) == {'schema', 'source_commit', 'run_start', 'run_stop',
                            'run_steps', 'window_hours', 'window_steps',
                            'committed_count', 'windows'} and
            record['schema'] == 'readyesm_monthly_windows_v2' and
            record['source_commit'] == COMMIT and
            record['run_start'] == '1993-01-01T00:00:00' and
            record['run_stop'] == '1993-03-01T00:00:00' and
            record['run_steps'] == 5664 and
            record['window_hours'] == 1416 and
            record['window_steps'] == 5664 and
            record['committed_count'] == 2 and
            set(record['windows']) == set(MONTHS),
            'monthly inventory identity or coverage differs')
    for month in MONTHS:
        receipt_path = model / 'months' / month / 'receipt.toml'
        expected = read_toml(receipt_path)
        expected['receipt_sha256'] = sha(receipt_path)
        require(record['windows'][month] == expected,
                f'{month}: monthly inventory and receipt differ')
    return record


def pair(model, month, identity, prefix):
    path = model / 'checkpoints' / month
    record = read_toml(path / 'receipt.toml')
    iteration = 2976 if month == '1993-01' else 5664
    require(set(record) == PAIR_KEYS and
            record['schema'] == 'readyesm_monthly_checkpoint_pair_v1' and
            record['source_commit'] == COMMIT and
            record['config_identity_sha256'] == identity and
            record['iteration'] == iteration and
            set(record['month_receipts']) == set(prefix),
            f'{month}: checkpoint pair identity differs')
    require(sha(path / 'model.jld2') == record['model_sha256'],
            f'{month}: checkpoint digest differs')
    for label, digest in record['month_receipts'].items():
        require(month_receipt(model, label, COMMIT) == digest,
                f'{month}: checkpoint month receipt differs: {label}')
    return record


def config(work, name, production_sha):
    receipt = json.loads((work / 'configs/derivation.json').read_text())
    require(receipt.get('schema') == 'v022_calendar_restart_config_derivation_v1' and
            receipt.get('source_commit') == COMMIT and receipt.get('source_tree') == TREE and
            receipt.get('production_sha256') == production_sha, 'config derivation differs')
    require(set(receipt.get('configs', {})) == {'control', 'resume'},
            'derived config set differs')
    config_path = work / 'configs' / (name + '.yml')
    require(receipt['configs'][name]['sha256'] == sha(config_path) and
            receipt['configs'][name]['duration_days'] == 59 and
            receipt['configs'][name]['output_dir'] == str(work / name / 'model_output'),
            f'{name}: derived config receipt differs')
    data = yaml.safe_load(config_path.read_text())
    require(data['output_dir'] == str(work / name / 'model_output') and
            data['duration_days'] == 59 and data['analysis_start_day'] == 0.0,
            f'{name}: derived run controls differ')
    production = yaml.safe_load((work / 'repo/config/production.yml').read_text())
    for key in ('output_dir', 'duration_days', 'analysis_start_day'):
        data.pop(key)
        production.pop(key)
    require(data == production, f'{name}: physical config differs from production')
    log = (work / 'config_identity.log').read_text()
    matches = re.findall(r'^V022_CALENDAR_RESTART_CONFIG_IDENTITY_PASS sha256=([0-9a-f]{64})$',
                         log, re.M)
    require(len(matches) == 1, f'{name}: config identity marker missing')
    return matches[0]


def audit(control_job, resume_job, compare_job, input_sha):
    require(sha(PACKET / 'inputs.sha256') == input_sha, 'packet manifest digest differs')
    require(set(manifest(PACKET / 'inputs.sha256', PACKET)) == PACKET_MEMBERS,
            'packet member set differs')
    external = PACKET / 'external_inputs.sha256'
    require(len(external.read_text().splitlines()) == 35,
            'external input count differs')
    subprocess.run(['sha256sum', '--strict', '--quiet', '-c', str(external)],
                   cwd=RAW_ROOT, check=True)
    require(git(SOURCE, 'rev-parse', 'HEAD') == COMMIT and
            git(SOURCE, 'rev-parse', 'HEAD^{tree}') == TREE and
            not git(SOURCE, 'status', '--porcelain', '--untracked-files=all'),
            'source checkout differs')
    control, c_receipt, c_files = job_result(control_job, 'control',
                                              'run_calendar.slurm', input_sha)
    resume, r_receipt, r_files = job_result(resume_job, 'resume',
                                            'run_calendar.slurm', input_sha)
    compare, x_receipt, x_files = job_result(compare_job, 'compare',
                                             'run_compare.slurm', input_sha)
    require(c_receipt.get('control_job') == '' and
            r_receipt.get('control_job') == control_job and
            r_receipt.get('control_result_manifest_sha256') == sha(control / 'result.sha256') and
            r_receipt.get('control_january_receipt_sha256') ==
                sha(control / 'control/model_output/checkpoints/1993-01/receipt.toml') and
            r_receipt.get('control_january_model_sha256') ==
                sha(control / 'control/model_output/checkpoints/1993-01/model.jld2') and
            x_receipt.get('control_job') == control_job and
            x_receipt.get('resume_job') == resume_job and
            x_receipt.get('control_result_manifest_sha256') == sha(control / 'result.sha256') and
            x_receipt.get('resume_result_manifest_sha256') == sha(resume / 'result.sha256'),
            'job dependency receipts differ')
    production_sha = sha(control / 'repo/config/production.yml')
    require(production_sha == sha(resume / 'repo/config/production.yml') ==
            sha(compare / 'repo/config/production.yml'), 'production config differs')
    c_id = config(control, 'control', production_sha)
    r_id = config(resume, 'resume', production_sha)
    require(c_id == r_id, 'model config identity differs')
    for work, mode in ((control, 'fresh'), (resume, 'resume')):
        marker = f'V021_MONTHLY_RUN_PASS mode={mode} iteration=5664 months=2 scored_hours=1416'
        require((work / 'run.log').read_text().splitlines().count(marker) == 1,
                f'{mode}: complete monthly runner marker differs')
    c_model = control / 'control/model_output'
    r_model = resume / 'resume/model_output'
    pair(c_model, MONTHS[0], c_id, MONTHS[:1])
    pair(c_model, MONTHS[1], c_id, MONTHS)
    # copy_prefix! copies only January month output, not its old checkpoint pair.
    pair(r_model, MONTHS[1], c_id, MONTHS)
    inventory(c_model)
    inventory(r_model)
    require(month_receipt(c_model, MONTHS[0], COMMIT) ==
            month_receipt(r_model, MONTHS[0], COMMIT), 'copied January receipt differs')
    compared = []
    for name in SCORED:
        compare_netcdf(c_model / name, r_model / name)
        compared.append(name)
    for month in MONTHS:
        for name in WINDOW:
            compare_netcdf(c_model / 'months' / month / name,
                           r_model / 'months' / month / name)
            compared.append(month + '/' + name)
    # The diagnostics writer records wall-clock creation time. All 210 diagnostic
    # variable values, schema, masks and other attributes still have to match.
    compare_netcdf(c_model / 'diagnostics.nc', r_model / 'diagnostics.nc',
                   ignore_global_attrs=('created_at_utc',),
                   normalize_repo_paths=(control / 'repo', resume / 'repo'))
    compared.append('diagnostics.nc')
    physical = read_toml(compare / 'compare/physical_exact.toml')
    require(physical.get('schema') == 'v022_calendar_restart_physical_exact_v1' and
            physical.get('source_commit') == COMMIT and
            physical.get('config_identity_sha256') == c_id and
            physical.get('control_checkpoint_sha256') ==
                sha(c_model / 'checkpoints/1993-02/model.jld2') and
            physical.get('resume_checkpoint_sha256') ==
                sha(r_model / 'checkpoints/1993-02/model.jld2') and
            physical.get('physical_groups') == {name: True for name in PHYSICAL_GROUPS} and
            physical.get('radiation_restart_state_exact') is True and
            physical.get('scored_callback_exact') is True and
            physical.get('month_callback_exact') is True,
            'physical endpoint comparison receipt differs')
    require((compare / 'compare.log').read_text().splitlines().count(
        f'V022_CALENDAR_RESTART_PHYSICAL_EXACT_PASS source={COMMIT}') == 1,
        'physical comparison marker differs')
    return {'schema': 'v022_calendar_restart_terminal_audit_v2', 'status': 'PASS',
            'source_commit': COMMIT, 'source_tree': TREE,
            'input_manifest_sha256': input_sha,
            'external_inputs_manifest_sha256': sha(PACKET / 'external_inputs.sha256'),
            'jobs': {'control': control_job, 'resume': resume_job, 'compare': compare_job},
            'result_manifest_sha256': {'control': sha(control / 'result.sha256'),
                                       'resume': sha(resume / 'result.sha256'),
                                       'compare': sha(compare / 'result.sha256')},
            'config_identity_sha256': c_id, 'netcdf_pairs_compared': len(compared),
            'physical_groups_exact': sorted(PHYSICAL_GROUPS),
            'radiation_restart_state_exact': True,
            'diagnostics_process_local_aerosol_writes': {'control': 1417, 'resume': 672},
            'v2_failed_audit_job': '7084961',
            'v2_auditor_sha256': sha(PACKET / 'audit_calendar.py'),
            'scope': 'production T31/L27 Jan–Feb control versus fresh-process Jan-checkpoint pickup, exact endpoint state, twelve scored/window NetCDF pairs and diagnostics.nc; diagnostics created_at_utc is exempt, ten clone-local data-input paths compare by identical data-relative suffix, and the one process-local aerosol-write counter requires exact int32 values 1417 and 672; rendered figure is outside exact comparison scope'}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('control_job')
    parser.add_argument('resume_job')
    parser.add_argument('compare_job')
    parser.add_argument('--input-sha', required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    require(all(re.fullmatch(r'[1-9][0-9]*', job) for job in
                (args.control_job, args.resume_job, args.compare_job)) and
            re.fullmatch(r'[0-9a-f]{64}', args.input_sha), 'bad job or digest')
    expected = Path(__file__).resolve().parent / f'audit_v3_{args.control_job}_{args.resume_job}_{args.compare_job}.json'
    require(args.output == expected and not args.output.exists() and
            not args.output.is_symlink() and
            all(not parent.is_symlink() for parent in args.output.parents),
            'auditor output must be new direct scratch receipt')
    record = audit(args.control_job, args.resume_job, args.compare_job, args.input_sha)
    args.output.write_text(json.dumps(record, indent=2, sort_keys=True) + '\n')
    print('V022_CALENDAR_RESTART_TERMINAL_AUDIT_PASS sha256=' + sha(args.output))


if __name__ == '__main__':
    main()
