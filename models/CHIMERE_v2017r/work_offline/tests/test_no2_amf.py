#!/usr/bin/env python3
"""Exercise the CHIMERE offline MPI filter with one synthetic TROPOMI pixel.

Usage: python test_no2_amf.py /path/to/CHIMERE_v2017r/work_offline/filter
Requires NumPy, SciPy and the MPI launcher for that build.
"""

import argparse
from datetime import date, timedelta
from pathlib import Path
import re
import shlex
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.io import netcdf_file


DAY = 153416
LON, LAT = 9.0, 45.0
Y0, R0 = 0.00015, 1.0e-8
LEVELS = 9
MEMBERS = 3
# Reference: satellite AMF divided by ensemble-mean model AMF for this fixture.
RATIO_ON = 2.32718505989254


def seed(case, amf, distributed, posterior, incoming_qc, outlier, adaptive):
    case.mkdir()
    x, y = np.meshgrid([LON - 0.1, LON, LON + 0.1], [LAT - 0.1, LAT, LAT + 0.1])
    stamp = (date(1601, 1, 1) + timedelta(days=DAY)).isoformat() + "_00:00:00"
    for m in range(MEMBERS):
        with netcdf_file(case / f"member{m + 1}.nc", "w") as f:
            for name, size in [
                ("Time", None), ("DateStrLen", 19), ("bottom_top", LEVELS),
                ("south_north", 3), ("west_east", 3),
            ]:
                f.createDimension(name, size)
            f.createVariable("Times", "c", ("Time", "DateStrLen"))[0] = np.frombuffer(
                stamp.encode("ascii"), dtype="S1"
            )
            plane = ("south_north", "west_east")
            f.createVariable("lon", "d", plane)[:] = x
            f.createVariable("lat", "d", plane)[:] = y
            f.createVariable("spfc", "d", ("Time", *plane))[0] = 1000.0
            for name, profile in [
                ("pres", np.linspace(1000, 200, LEVELS)),
                ("NO2", np.linspace(9 - m * 3, 2 + m * 4, LEVELS)),
            ]:
                var = f.createVariable(name, "d", ("Time", "bottom_top", *plane))
                var[0] = np.broadcast_to(profile[:, None, None], (LEVELS, 3, 3))

    pressure = " ".join(map(str, np.linspace(100_000, 1_000, 34)))
    kernel = " ".join(map(str, np.linspace(0.2, 0.8, 34)))
    (case / "obs_seq.in").write_text(f""" obs_sequence
obs_kind_definitions
1
1 SAT_NO2_TROPOMI
num_copies: 1 num_qc: 1
num_obs: 1 max_num_obs: 1
observation
Quality Control
first: 1 last: 1
OBS 1
{Y0}
{incoming_qc}
-1 -1 -1
obdef
loc3d
{np.deg2rad(LON)} {np.deg2rad(LAT)} 1.0 1
kind
1
kernel_trop_px{1:8d}
{kernel}
pressure_px{1:8d}
{pressure}
amf_tm5{1:8d}
2.0
0 {DAY}
{R0}
""")
    (case / "input.nml").write_text(f"""&probit_transform_nml
/
&algorithm_info_nml
/
&filter_nml
   single_file_in = .false.,
   input_state_files = 'member1.nc', 'member2.nc', 'member3.nc',
   single_file_out = .false.,
   output_state_files = 'out1.nc', 'out2.nc', 'out3.nc',
   stages_to_write = 'output',
   output_mean = .false.,
   output_sd = .false.,
   output_members = .true.,
   num_output_state_members = 3,
   num_output_obs_members = 3,
   ens_size = 3,
   num_groups = 1,
   distributed_state = .{str(distributed).lower()}.,
   compute_posterior = .{str(posterior).lower()}.,
   obs_sequence_in_name = 'obs_seq.in',
   obs_sequence_out_name = 'obs_seq.final',
   init_time_days = {DAY},
   init_time_seconds = 0,
   inf_flavor = 0, {2 if adaptive else 0},
   inf_sd_initial = 0.6, 0.6,
/
&ensemble_manager_nml
/
&assim_tools_nml
   cutoff = 0.02,
/
&cov_cutoff_nml
/
&reg_factor_nml
/
&obs_sequence_nml
   write_binary_obs_sequence = .false.,
/
&obs_kind_nml
   assimilate_these_obs_types = 'SAT_NO2_TROPOMI',
/
&location_nml
   horiz_dist_only = .true.,
/
&model_nml
   chimere_template_filename = 'member1.nc',
   state_variables = 'pres','QTY_PRESSURE','NA','NA','NO_UPDATE',
                     'spfc','QTY_SURFACE_PRESSURE','NA','NA','NO_UPDATE',
                     'NO2','QTY_NO2','NA','NA','UPDATE',
   time_step_days = 0,
   time_step_seconds = 5000,
/
&utilities_nml
   TERMLEVEL = 1,
   write_nml = 'none',
/
&state_vector_io_nml
/
&quality_control_nml
   input_qc_threshold = 3.0,
   outlier_threshold = {outlier},
/
&obs_def_SAT_NO2_TROPOMI_nml
   amf_correction = .{str(amf).lower()}.,
   model_vcoord = {','.join(map(str, range(1, LEVELS + 1)))},
   vertical_coord_type = 1,
/
""")


def read_obs_sequence(path):
    lines = path.read_text().splitlines()
    copy_header = next(i for i, line in enumerate(lines) if "num_copies:" in line)
    n_copies, n_qc = map(int, re.findall(r"\d+", lines[copy_header]))
    labels = [" ".join(line.split()) for line in lines[copy_header + 2:copy_header + 2 + n_copies + n_qc]]
    index = next(i for i, line in enumerate(lines) if line.split() == ["OBS", "1"])
    values = map(float, lines[index + 1:index + 1 + len(labels)])
    return dict(zip(labels, values)), float(lines[-1])


def collocated_state(case, prefix):
    state = []
    for m in range(1, MEMBERS + 1):
        with netcdf_file(case / f"{prefix}{m}.nc", mmap=False) as f:
            state.append(float(f.variables["NO2"][0, 0, 1, 1]))
    return np.asarray(state)


def run(case, executable, launcher, ranks, amf, *, distributed=False,
        posterior=True, incoming_qc=0, outlier=-1.0, adaptive=False, expected_qc=0):
    seed(case, amf, distributed, posterior, incoming_qc, outlier, adaptive)
    original_obs_seq = (case / "obs_seq.in").read_bytes()
    result = subprocess.run(
        [*launcher, "-n", str(ranks), str(executable)], cwd=case,
        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120,
    )
    if result.returncode:
        raise RuntimeError(f"{case.name} returned {result.returncode}:\n{result.stdout}")
    assert (case / "obs_seq.in").read_bytes() == original_obs_seq
    obs, variance = read_obs_sequence(case / "obs_seq.final")
    ratio = RATIO_ON if amf and not incoming_qc else 1.0
    np.testing.assert_allclose([obs["observation"], variance], [Y0 * ratio, R0 * ratio**2], rtol=1e-10, atol=0)
    prior = collocated_state(case, "member")
    analysis = collocated_state(case, "out")
    assert obs["DART quality control"] == expected_qc, obs
    if expected_qc:
        np.testing.assert_array_equal(analysis, prior)
    else:
        h = np.array([obs[f"prior ensemble member {m}"] for m in range(1, MEMBERS + 1)])
        # With one observation and no inflation, the EAKF mean increment at the
        # exact horizontal observation location is the scalar Kalman increment.
        cov_xh = np.cov(prior, h, ddof=1)[0, 1]
        change = cov_xh * (obs["observation"] - h.mean()) / (h.var(ddof=1) + variance)
        np.testing.assert_allclose(analysis.mean() - prior.mean(), change, rtol=1e-6, atol=1e-9)
        if amf:
            wrong_change = cov_xh * (obs["observation"] - h.mean()) / (h.var(ddof=1) + R0)
            assert not np.isclose(change, wrong_change, rtol=0.01, atol=1e-9)
    print(f"{case.name}: y={obs['observation']:.12g}, R={variance:.12g}, "
          f"state mean increment={analysis.mean() - prior.mean():.12g}")
    return analysis


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("filter", type=Path)
    parser.add_argument("--mpirun", default="mpirun")
    parser.add_argument("--work-dir", type=Path, help="retain the fixture and outputs in this directory")
    args = parser.parse_args()
    exe = args.filter.resolve(strict=True)
    mpi = shlex.split(args.mpirun)

    def verify(path):
        on = run(path / "amf-on-1", exe, mpi, 1, True)
        off = run(path / "amf-off-1", exe, mpi, 1, False)
        # Three members over two ranks exercise uneven AMF weights in transpose mode.
        for label, kwargs, expected in [
            ("amf-on-2", {"amf": True}, on),
            ("amf-off-2", {"amf": False}, off),
            ("amf-on-distributed-2", {"amf": True, "distributed": True}, on),
            ("amf-on-no-post-2", {"amf": True, "posterior": False}, on),
            ("amf-on-adaptive-2", {"amf": True, "adaptive": True}, on),
            ("amf-on-outlier-pass-2", {"amf": True, "outlier": 2.3}, on),
        ]:
            np.testing.assert_allclose(run(path / label, exe, mpi, 2, **kwargs), expected, rtol=1e-8)
        run(path / "amf-on-outlier-reject-2", exe, mpi, 2, True, outlier=1.8, expected_qc=7)
        run(path / "bad-incoming-qc-2", exe, mpi, 2, True,
            distributed=True, incoming_qc=99, expected_qc=6)

    if args.work_dir:
        args.work_dir.mkdir(parents=True, exist_ok=True)
        verify(args.work_dir)
    else:
        with TemporaryDirectory(prefix="dart-chimere-no2-amf-") as directory:
            verify(Path(directory))


if __name__ == "__main__":
    main()
