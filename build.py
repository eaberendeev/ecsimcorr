#!/usr/bin/env python3
import argparse
import importlib.util
import os
import shlex
import shutil
import subprocess
import sys

default_workdir = "./_build/bin"

def run(cmd, cwd=None):
    print(f"+ {cmd}")
    subprocess.check_call(cmd, shell=True, cwd=cwd)


def main():
    parser = argparse.ArgumentParser(description="Build beren3d with CMake.")
    parser.add_argument(
        "--type",
        default="Release",
        choices=["Debug", "Release", "DebugWithO2"],
        help="CMAKE_BUILD_TYPE",
    )
    parser.add_argument(
        "--copy_sources",
        default="0",
        choices=["0", "1"],
    )
    parser.add_argument(
        "--rebuild", action="store_true", help="Remove _build before configure"
    )
    parser.add_argument("--rerun", action="store_true", help="Remove workdir")

    parser.add_argument(
        "--jobs", type=int, default=os.cpu_count() or 8, help="Parallel build jobs"
    )
    parser.add_argument(
        "--tests", action="store_true", help="Build and run tests (skips simulation)"
    )
    parser.add_argument(
        "--test",
        default="all",
        help="Test or group: 'domain', 'wall_scenarios', 'field_solve', 'particle_motion', "
        "'collisions', 'neutral_collision_invariants', 'coulomb_relaxation', 'coulomb', "
        "or 'all' (default: fast unit suite, not validation)",
    )
    parser.add_argument(
        "--timers",
        default="0",
        help="Build timers (full and timer tree) or not, values: 1 (on), 0(off, default)",
    )
    parser.add_argument(
        "--timers_memory",
        default="0",
        help="Profile also with full timer memory (re/de)allocation functions: levels of profiling: "
             "0 (disable, default), 1 ((re/de)allocations), 2 (memcpy and memset also)",
    )
    parser.add_argument(
        "--mpi",
        default="auto",
        choices=["auto", "on", "off"],
        help="MPI build mode: auto (use MPI if found, default), on (require MPI), off (serial/OpenMP only)",
    )
    parser.add_argument(
        "--config",
        default=None,
        help="Config script and its arguments in one string, e.g. "
        "\"configs/perf/generic_config.py -type dense -collisions 1\" (default: ./gen_config.py)",
    )
    args = parser.parse_args()
    cmake_config = []

    root = os.path.abspath(os.path.dirname(__file__))
    build_dir = os.path.join(root, "_build_")
    if args.type == "Debug":
        build_dir += "debug"
        cmake_config.append(f"-DCMAKE_BUILD_TYPE={args.type}")
    elif args.type == "DebugWithO2":
        cmake_config.append(f"-DCMAKE_BUILD_TYPE=Debug")
        cmake_config.append(f"-DCMAKE_CXX_FLAGS=-O2")
        build_dir += "debug_O2"
    elif args.type == "Release":
        build_dir += "release"
        cmake_config.append(f"-DCMAKE_BUILD_TYPE={args.type}")
    else:
        print("incorrect build type: ", args.type)
        exit(1)

    src_dir = os.path.join(root, "srcBeren")

    if args.rebuild and os.path.isdir(build_dir):
        print(f"Removing build dir: {build_dir}")
        shutil.rmtree(build_dir)

    os.makedirs(build_dir, exist_ok=True)


    if args.timers == "1" or args.tests:
        cmake_config.append( f"-DUSE_TIMERS=On")
    else:
        cmake_config.append( f"-DUSE_TIMERS=Off")

    if args.timers_memory:
        cmake_config.append( f"-DMEMORY_TIMERS_LEVEL={args.timers_memory}")
    else:
        cmake_config.append( f"-DMEMORY_TIMERS_LEVEL=0")

    cmake_config.append(f"-DUSE_MPI={args.mpi.upper()}")
    if args.tests:
        cmake_config.append("-DBUILD_TESTS=ON")
    cmake_config.append(src_dir)

    run(f"cmake {' '.join(cmake_config)}", cwd=build_dir)
    run(f"cmake --build . -j{args.jobs}", cwd=build_dir)
    run(f"cmake --install .", cwd=build_dir)

    bin_path = os.path.join(build_dir, "bin", "beren3d")
    if not os.path.exists(bin_path):
        print("Error: binary not found after build:", bin_path, file=sys.stderr)
        sys.exit(1)

    print("\nBuild finished.")
    print("Binary:", bin_path)
    print(
        "Tip: For Debug run directly from _build/bin, for runs use gen_config + run_local.sh."
    )

    if args.tests:
        print("\nRunning tests...")
        test_bin_dir = os.path.join(build_dir, "bin")
        if args.test == "all":
            # "all" is the fast unit label; validation runs stay explicit.
            run(f"cmake --build . --target run_tests", cwd=build_dir)
        elif args.test in ("collisions", "coulomb_relaxation"):
            run(f"cmake --build . --target run_{args.test}", cwd=build_dir)
        elif args.test in ("coulomb", "coulomb_relaxation_experiment"):
            # Results go to a dedicated, gitignored test_results/<test>/ folder
            # (one subfolder per test).  The analysis/plot scripts stay in the
            # test source folder and are run with the results folder as CWD, so
            # all CSV/JSON/PNG outputs land in test_results/coulomb/.
            coulomb_src = os.path.join(src_dir, "tests", "coulomb")
            results_dir = os.path.join(root, "test_results", "coulomb")
            os.makedirs(results_dir, exist_ok=True)
            coulomb_exe = os.path.join(test_bin_dir, "coulomb")
            if not os.path.isfile(coulomb_exe):
                print(f"Error: test executable not found: {coulomb_exe}", file=sys.stderr)
                sys.exit(1)
            run(coulomb_exe, cwd=results_dir)
            run(f"python3 {os.path.join(coulomb_src, 'check_relaxation.py')}", cwd=results_dir)
            run(f"python3 {os.path.join(coulomb_src, 'compare_theory.py')}", cwd=results_dir)
            run(f"python3 {os.path.join(coulomb_src, 'plot_coulomb.py')}", cwd=results_dir)
        else:
            test_exe = os.path.join(test_bin_dir, args.test)
            if not os.path.isfile(test_exe):
                print(f"Error: test executable not found: {test_exe}", file=sys.stderr)
                sys.exit(1)
            run(test_exe, test_bin_dir)
        print("Tests finished.")
        return

    config_args = shlex.split(args.config) if args.config else [os.path.join(root, "gen_config.py")]
    config_path = os.path.abspath(config_args.pop(0))

    if not os.path.isfile(config_path):
        print(f"Error: config not found: {config_path}", file=sys.stderr)
        sys.exit(1)

    spec = importlib.util.spec_from_file_location("gen_config", config_path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    workdir = mod.generate_config(config_args) if config_args else mod.generate_config()
    numprocs = getattr(mod, "NumProcs", 4)

    if args.rerun:
        print(f"Removing work directory: {workdir}")
        shutil.rmtree(workdir, ignore_errors=True)

    if args.type == "Debug":
        print("Running in Debug mode.")
    else:
        print("Running in Release mode.")
    if os.path.exists(workdir):
        if args.rerun:
            shutil.rmtree(workdir)
        else:
            print(
                f"Ошибка: рабочая директория {workdir} уже существует. Используйте --rerun для удаления.",
                file=sys.stderr,
            )
            sys.exit(1)
    os.makedirs(workdir)

    shutil.copy(build_dir + "/bin/" + "beren3d", workdir)
    shutil.copy(config_path, workdir + "/gen_config.py")
    shutil.copy("run.sh", workdir)
    shutil.copy("build.py", workdir)
    shutil.copytree("bplot", workdir + "/bplot", ignore=shutil.ignore_patterns("__pycache__"))

    if args.copy_sources == "1":
        shutil.copytree("srcBeren", workdir + "/srcBeren")
        shutil.copytree("PlotScripts", workdir + "/PlotScripts")

    for fname in ["system_config.json", "particles_config.json", "phys.par"]:
        src = fname
        if os.path.isfile(src):
            shutil.copy(src, workdir)
        else:
            print(f"Предупреждение: файл {fname} не найден")
            sys.exit(1)

    with open("workdir.tmp", "w") as f:
        f.write(workdir + "\n")
        f.write(str(numprocs) + "\n")


if __name__ == "__main__":
    main()
