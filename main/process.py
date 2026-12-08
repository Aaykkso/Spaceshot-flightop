"""Store general debugging, saving, and printing processes."""

import subprocess
import warnings
from datetime import datetime
from pathlib import Path
import sys

import main.formats as formats

debug = False
output_dir_main = Path(__file__).resolve().parent / "Simulations"
output_dir_main.mkdir(parents=True, exist_ok=True)
output_dir_summary = output_dir_main / f"Summary_(generated_on):_{datetime.now().replace(microsecond=0)}"
output_dir_summary.mkdir(parents=True, exist_ok=True)


def status_update(message: str, newline: bool = False, prefix: str = ""):
    status = f"{prefix} | {message}" if prefix else message
    if newline:
        print(f"\r\033[2K{status}", flush=True)
    else:
        print(f"\r\033[2K{status}", end="", flush=True)


def ignore_warnings():
    warnings.filterwarnings(
        "ignore",
        message=r"divide by zero encountered",
        category=RuntimeWarning,
        module=r"rocketpy\.mathutils(?:\..*)?",
    )
    warnings.filterwarnings(
        "ignore",
        message=r"invalid value encountered in divide",
        category=RuntimeWarning,
        module=r"rocketpy\.mathutils(?:\..*)?",
    )
    warnings.filterwarnings(
        "ignore",
        message=r"divide by zero encountered in divide",
        category=RuntimeWarning,
        module=r"scipy\.interpolate(?:\..*)?",
    )


def auto_commit(message="Automatic commit"):
    status_update("Committing results to GitHub", prefix=formats.main_str)
    subprocess.run(["git", "add", "."], check=True)
    subprocess.run(["git", "commit", "-m", message], check=True)
    subprocess.run(["git", "push"], check=True)
    print()
    if debug:
        status_update("auto_commit completed", newline=True, prefix=formats.main_str)

def quit_early():
    import main.analysis as analysis
    print("Analyzing and saving existing progress...")
    analysis.summary_df.to_csv(analysis.Summary_Path, index=False)
    if not analysis.summary_df.empty:
        analysis.plot_scatter()
    analysis.write_about(run_error=True)
    auto_commit()
    print("Closing program...")
    sys.exit()
