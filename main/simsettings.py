"""Store simulation settings."""

rp_env = 1
hwm = 0.001
ussa = 1

altmax = 150000

is_today = False
year_lower = 2000
year_upper = 2026
day_lower = 91 #April 1
day_upper = 120 #April 30
#Randomly selected hours between hour_lower and hour_upper will convert to either 5AM or 5PM MST, or 12AM/12PM UTC
#Values listed are in MST
hour_lower = 15 #3 PM
hour_upper = 18 #6 PM

timeinit = 1
hour_inc = 4
toggle_wind_bool = True
uwyo_retry_lim = 10
