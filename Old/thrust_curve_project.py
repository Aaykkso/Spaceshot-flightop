import numpy as np
import pandas as pd

CSV_path = "SuperLokiHeadBATES_thrust.csv"

df = pd.read_csv(CSV_path)

lbf_to_n = 4.44822162

print(df)

force_sum = df["thrust_lbf"].sum()

force_sum *= lbf_to_n

impulse = force_sum * 0.001

print(force_sum)

print(f"Impulse is {impulse} N*s")