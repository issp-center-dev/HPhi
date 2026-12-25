"""The tutorial driver must propagate a failed command and require fresh outputs."""
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


samples = Path(__file__).resolve().parents[1] / "samples"
with tempfile.TemporaryDirectory(dir=Path.cwd()) as temp:
    work = Path(temp)
    executable = work / "HPhi executable"
    executable.symlink_to(Path(sys.argv[1]).resolve())
    for name in ("tutorial_1.3", "tutorial_1.6"):
        shutil.copytree(samples / name, work / name)

    def run(binary):
        return subprocess.run([sys.executable, str(samples / "do_all.py"), str(binary)],
                              cwd=work, capture_output=True, text=True)

    result = run(executable)
    assert result.returncode == 0, (result.stdout, result.stderr)
    assert (work / "tutorial_1.3/output/Eigenvalue.dat").stat().st_size > 0
    assert (work / "tutorial_1.6/output/zvo_energy.dat").stat().st_size > 0

    # A successful no-op must not make yesterday's FullDiag result pass.
    result = run(shutil.which("true"))
    assert result.returncode != 0 and "did not update" in result.stderr, result
    # The runner must also propagate a failure before a successful last command.
    (work / "tutorial_1.3/run.sh").write_text('false\necho unreachable\n')
    result = run(executable)
    assert result.returncode != 0 and "run.sh exited" in result.stderr, result
