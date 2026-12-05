"""
Test code to debug here
"""

def select_utc_sounding_time(mst_hour: float) -> tuple[int, int]:
    """Return the UTC day offset and nearest 00/12 UTC sounding hour."""
    ut = mst_hour + 7
    remainder = ut % 12
    if remainder > 6:
        selected = (ut - remainder) + 12
    else:
        selected = ut - remainder

    selected_utc = int(round(selected))
    day_offset, ut_hour = divmod(selected_utc, 24)
    return day_offset, ut_hour

for num in range(0, 24):
    print(select_utc_sounding_time(num))