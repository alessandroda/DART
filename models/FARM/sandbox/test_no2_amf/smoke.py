#!/usr/bin/env python3
"""Exercise the actual FARM filter on a synthetic TROPOMI pixel.

After building the FARM MPI filter, run:
    python smoke.py ../../work/filter

Requires NumPy, SciPy and the MPI launcher for that build. Use --mpirun
to supply site-specific launcher options. No Arpae data are needed.
"""

import argparse
import math
from pathlib import Path
import re
import shlex
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.io import netcdf_file


def seed(a, flag, distributed):
    a.mkdir()
    z=[20,65,125,210,325,480,690,975,1360]
    # Identical pressure grids but different concentration profiles across members.
    for m in range(3):
        with netcdf_file(a / f"member{m + 1}.nc", "w") as f:
            for name, vals in [("time",[153416.0]),("x",[8.9,9.1]),("y",[44.9,45.1]),("z",z)]:
                f.createDimension(name,len(vals))
                v=f.createVariable(name,"d",(name,))
                v[:]=vals
                if name=="time":
                    v.units=b"days since 1601-01-01 00:00:00"
                    v.calendar=b"gregorian"
            for name, vals in [
                ("P",np.linspace(1000,200,len(z))),
                ("SP",np.full(len(z),1000)),
                ("c_NO2",np.linspace(9-m*3,2+m*4,len(z))),
            ]:
                if name == "SP":
                    v=f.createVariable(name,"d",("y","x"))
                    v[:]=vals[0]
                else:
                    v=f.createVariable(name,"d",("z","y","x"))
                    v[:]=np.broadcast_to(vals[:,None,None], (len(z),2,2))
    press = np.linspace(100_000, 1_000, 34)
    kernel = np.linspace(0.2, 0.8, 34)
    (a/"obs_seq.in").write_text(f""" obs_sequence
obs_kind_definitions
1
1 SAT_NO2_TROPOMI
num_copies: 1 num_qc: 1
num_obs: 1 max_num_obs: 1
observation
Quality Control
first: 1 last: 1
OBS 1
0.00015
0.0
-1 -1 -1
obdef
loc3d
{np.deg2rad(9.0)} {np.deg2rad(45.0)} 20.0 3
kind
1
kernel_trop_px{1:8d}
{' '.join(str(v) for v in kernel)}
pressure_px{1:8d}
{' '.join(str(v) for v in press)}
amf_tm5{1:8d}
2.0
0 153416
1.0e-8
""")
    (a/"input.nml").write_text(f"""&probit_transform_nml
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
   distributed_state = .{distributed}.,
   obs_sequence_in_name = 'obs_seq.in',
   obs_sequence_out_name = 'obs_seq.final',
   init_time_days = 153416,
   init_time_seconds = 0,
   inf_flavor = 0, 0,
   output_forward_op_errors = .true.,
/
&ensemble_manager_nml
/
&assim_tools_nml
   cutoff = 0.02,
   print_every_nth_obs = 1,
   trace_no2_amf_obs_key = 1,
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
   farm_template_filename = 'member1.nc',
   state_variables = 'P','QTY_PRESSURE','NA','NA','NO_UPDATE',
                     'SP','QTY_SURFACE_PRESSURE','NA','NA','NO_UPDATE',
                     'c_NO2','QTY_NO2','NA','NA','UPDATE',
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
   outlier_threshold = -1.0,
/
&obs_def_SAT_NO2_TROPOMI_nml
   amf_correction = .{flag}.,
   model_vcoord = {','.join(map(str,z))},
/
""")


def check_run(workdir, executable, launcher, label, tasks, amf, distributed):
    case = workdir / label
    seed(case, "true" if amf else "false", "true" if distributed else "false")
    result = subprocess.run(
        [*launcher, "-n", str(tasks), str(executable)],
        cwd=case, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        timeout=120, check=False,
    )
    if result.returncode:
        raise RuntimeError(f"{label} exited {result.returncode}:\n{result.stdout}")
    trace = re.findall(
        r"NO2 AMF key=1\s+y0=\s*(\S+)\s+R0=\s*(\S+)\s+r=\s*(\S+)"
        r"\s+y_used=\s*(\S+)\s+R_used=\s*(\S+)", result.stdout,
    )
    assert len(trace) == 1, (label, result.stdout)
    y0, r0, ratio, y_used, r_used = map(float, trace[0])
    assert math.isclose(ratio, 2.32718505989254 if amf else 1.0, rel_tol=1e-6), (label, ratio)
    assert math.isclose(y_used, y0 * ratio, rel_tol=1e-12), (label, y_used)
    assert math.isclose(r_used, r0 * ratio**2, rel_tol=1e-12), (label, r_used)
    # Posterior diagnostics are enabled but must not overwrite the raw retrieval or variance.
    final = (case / "obs_seq.final").read_text()
    obs_line = re.search(r"^\s*OBS\s+1\s*\n\s*(\S+)", final, flags=re.MULTILINE)
    assert obs_line and math.isclose(float(obs_line[1]), y0, rel_tol=1e-12), label
    assert math.isclose(float(final.split()[-1]), r0, rel_tol=1e-12), label
    print(f"{label}: r={ratio:.12g}, y_used={y_used:.12g}, R_used={r_used:.12g}")
    return y_used, r_used


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("filter", type=Path)
    parser.add_argument("--mpirun", default="mpirun")
    args = parser.parse_args()
    exe = args.filter.resolve(strict=True)
    launcher = shlex.split(args.mpirun)
    with TemporaryDirectory(prefix="dart-no2-amf-") as tmp:
        path = Path(tmp)
        on = check_run(path, exe, launcher, "amf-on-1", 1, True, False)
        off = check_run(path, exe, launcher, "amf-off-1", 1, False, False)
        # 3 members over 2 ranks: this exercises uneven AMF weights.
        for mode, amf, distributed, reference in [
            ("amf-on-2", True, False, on),
            ("amf-off-2", False, False, off),
            ("amf-on-distributed-2", True, True, on),
        ]:
            distributed_result = check_run(path, exe, launcher, mode, 2, amf, distributed)
            assert all(math.isclose(a, b, rel_tol=1e-12)
                       for a, b in zip(distributed_result, reference)), mode


if __name__ == "__main__":
    main()
