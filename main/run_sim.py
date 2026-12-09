import main.main as main
import main.analysis as analysis

"""
Run monte carlo sim here:

trials = number of trials
dt = simulation timestep (in seconds)

all other settings can be found under simsettings.py with dart properties under properties.py

Please note that running the sim will delete existing trials and summaries from the GitHub.
Save important results before running. 
"""

"""
main.main(
    trials = 300,
    dt = 0.1
)
"""

analysis.backup_analysis(summary_dir="Summary_(generated_on):_2026-12-09 14:49:03")