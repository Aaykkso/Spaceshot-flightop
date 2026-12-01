"""
Test code to debug here
"""

def mst_to_ut(hour: float): #converts ut time to mountain standard time (not daylight savings)
    ut = (hour + 7)%24
    mod = ut%12 #need to force into 12-hour intervals for uwyo sounding
    if mod > 6: #round to nearest 12-hour interval
        select = (ut - mod) + 12
    else:
        select = (ut - mod)
    utout = int(round(select%24))
    return utout

for num in range(0, 24):
    print(mst_to_ut(num))