"""COCONUT table of Rutter et al. (2026) to parquet."""
import sys
sys.path.insert(0, "code/natprod")
import safeload
df = safeload.load("data/rutter2026/Data/Dataset/all_coconut_60.pkl")
df.drop(columns=["BertzOutput"]).to_parquet("output/natprod/coconut60.parquet")
print(df.shape)
