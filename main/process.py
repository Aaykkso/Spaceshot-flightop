"""Store general debugging, plotting, saving, and printing processes here"""
import main.formats as formats

import warnings
from pathlib import Path
import datetime
from datetime import datetime
import subprocess

class terminal:
    debug = False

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

class savework:
    def auto_commit(message="Automatic commit"): #auto commit function so we don't lose large simulations
        terminal.status_update("Committing results to GitHub", prefix=formats.main_str)

        # Stage all changes
        subprocess.run(["git", "add", "."], check=True)

        # Commit changes
        subprocess.run(
            ["git", "commit", "-m", message],
            check=True
        )

        # Push to GitHub
        subprocess.run(["git", "push"], check=True)

        print()

        if terminal.debug:
            terminal.status_update("auto_commit completed", newline=True, prefix=formats.main_str)

class paths:
    output_dir_main = Path(__file__).resolve().parent / "Simulations"
    output_dir_main.mkdir(parents=True, exist_ok=True)
    output_dir_summary = output_dir_main / f"Summary_(generated_on):_{datetime.now().replace(microsecond=0)}"
    output_dir_summary.mkdir(parents=True, exist_ok=True)