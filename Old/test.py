"""
Test code to debug here
"""

import numpy as np

def select_utc_sounding_time(mst_hour: float) -> tuple[int, int]:
    ut = mst_hour + 7
    remainder = ut % 12
    selected = (ut - remainder) + 12 if remainder > 6 else (ut - remainder)
    selected_utc = int(round(selected))
    return divmod(selected_utc, 24)

hour_list = np.arange(
    8,
    20 + (1 / 4),
    1 / 4,
)
for hour in hour_list: #make the hour portion of date_df represent the hour that gets selected from select_utc_sounding_time()
    index = np.where(hour_list == hour)[0]
    hour_list[index] = ((select_utc_sounding_time(hour)[1] - 7) + 24)%24 #select_utc_sounding_time returns a tuple. This converts to UTC, then back to MST in order to round to nearest 5AM or 5PM in MST

print(hour_list)
