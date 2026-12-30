#!/usr/bin/env python3
"""Generate a test-only main.F90 with binary64 state and cost dumps.

Compile the generated copy instead of the normal main.F90, with identical
flags and the same module paths and objects. Never overwrite normal sources.
Works for both the pre-migration and library-based EnKF_MS main program.
"""
import argparse
from pathlib import Path
import re
import shlex
import subprocess
import tempfile


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("destination", type=Path,
                   help="generated Fortran source, or executable with --build-dir")
    p.add_argument("--build-dir", type=Path,
                   help="compile and link using this existing isolated EnKF_MS build")
    args = p.parse_args()
    if args.source.resolve() == args.destination.resolve():
        p.error("use a different output path; never overwrite the original")
    source = args.source.read_text()
    anchor = "   call model_finalize()"
    if source.count(anchor) != 1:
        p.error("unexpected main program; could not locate the snapshot insertion point")
    snapshot = """! Full-precision regression snapshot (test-only build).
   block
      integer iu,jj,kk
      open(newunit=iu,file=trim(outdir)//'/compare_state.bin', &
           status='replace',access='stream',form='unformatted')
      do jj=1,nrens
         do kk=0,nrt
            write(iu) win(kk,jj)%atmos,win(kk,jj)%ocean
         enddo
      enddo
      do kk=0,nrt
         write(iu) refout(kk)%atmos,refout(kk)%ocean
      enddo
      close(iu)
      open(newunit=iu,file=trim(outdir)//'/compare_cost.bin', &
           status='replace',access='stream',form='unformatted')
      write(iu)costf
      close(iu)
   end block

"""
    # FFTW_MEASURE may pick different algorithms on different runs. Export
    # the baseline wisdom immediately after model_init; import that same
    # wisdom before model_init in the candidate. This preserves the actual
    # production planner flags and controls an otherwise unrelated variable.
    init = "   call model_init()"
    if source.count(init) != 1:
        p.error("unexpected main program; could not locate the model initialization")
    wisdom = """! Regression only: use the same FFTW_MEASURE plan in the two programs.
   block
      use, intrinsic :: iso_c_binding, only: c_int,c_char,c_null_char
      interface
         function import_wisdom(filename) bind(C,name='fftw_import_wisdom_from_filename') result(rc)
            import c_int,c_char
            character(kind=c_char), intent(in) :: filename(*)
            integer(c_int) rc
         end function
         function export_wisdom(filename) bind(C,name='fftw_export_wisdom_to_filename') result(rc)
            import c_int,c_char
            character(kind=c_char), intent(in) :: filename(*)
            integer(c_int) rc
         end function
      end interface
      logical present_wisdom
      inquire(file='compare_fftw.wisdom',exist=present_wisdom)
      if (present_wisdom) then
         if (import_wisdom('compare_fftw.wisdom'//c_null_char)==0) error stop 'cannot import FFTW wisdom'
      endif
      call model_init()
      if (export_wisdom('compare_fftw.wisdom'//c_null_char)==0) error stop 'cannot export FFTW wisdom'
   end block
"""
    instrumented = source.replace(init, wisdom).replace(anchor, snapshot + anchor)
    if args.build_dir is None:
        args.destination.write_text(instrumented)
    else:
        build_snapshot(args.source, args.destination, args.build_dir, instrumented)


def build_snapshot(source, destination, build, instrumented):
    """Use the exact flags and objects recorded by make, not guessed flags."""
    build = build.resolve()
    destination = destination.resolve()
    if destination == build/"multiscale":
        raise ValueError("refusing to overwrite the normal model executable")
    flags = (build/".enkf_ms.flags").read_text().splitlines()
    if flags and flags[0] == "EnKF_analysis shared modules v1":
        flags.pop(0)
    if len(flags) != 8:
        raise ValueError("unrecognized build flags; generate the source and compile manually")
    fc, compiler, compile_flags, link_flags, libdir, libs, _, _ = flags
    fc = shlex.split(fc)
    sources = re.findall(r"[A-Za-z0-9_]+\.F90", (source.parent/"source.files").read_text())
    if "main.F90" not in sources:
        raise ValueError("cannot determine the application object list")
    objects = [str(build/Path(name).with_suffix(".o")) for name in sources if name != "main.F90"]
    analysis, sampling = build/"deps/analysis", build/"deps/sampling"
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="enkf-snapshot-build-") as tmp:
        src, obj = Path(tmp)/"main.F90", Path(tmp)/"main.o"
        src.write_text(instrumented)
        includes = ["-I"+str(p) for p in (build, analysis, sampling)]
        subprocess.run(fc+shlex.split(compile_flags)+includes+["-c", str(src), "-o", str(obj)],
                       check=True, cwd=tmp)
        subprocess.run(fc+shlex.split(link_flags)+["-o", str(destination), str(obj)]+objects
                       +[str(analysis/"libenkfanalysis.a"), str(sampling/"libsampling.a")]
                       +shlex.split(libdir)+shlex.split(libs), check=True, cwd=tmp)
    print(f"Built test-only snapshot executable: {destination}")


if __name__ == "__main__":
    main()
