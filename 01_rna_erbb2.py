import pandas as pd

url = "https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-BRCA.star_fpkm.tsv.gz"
# Lee solo la fila de ERBB2 (más lento pero ahorra disco)
df = pd.read_csv(url, sep="\t", index_col=0, compression="gzip")
#erbb2 = df.loc["ENSG00000141736.14"]  # o df.loc["ENSG00000141736"]
#erbb2.to_csv("erbb2_fpkm.csv")
#mki67 = df.loc["ENSG00000148773.14"]
#mki67.to_csv("mki67_fpkm.csv")
cdh1 = df.loc["ENSG00000039068.19"]
cdh1.to_csv("cdh1_fpkm.csv")