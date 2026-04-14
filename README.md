# TFM-code-
Characterization of bacterial species of the oral microbiota with MinION and their relationship with periodontal pathologies

# Comandos utilizados a lo largo de este Trabajo de Fin de Grado.
# A.	Agrupación de lecturas por barcode: 

for d in fastq_pass/barcode*; do
  b=$(basename $d)
  cat $d/*.fastq.gz > ${b}.fastq.gz
done

# B.	Instalación del software Kraken 2 en el sistema operativo: 

sudo apt install kraken2

# C.	Descarga de la base de datos Silva 16S y su construcción: 

kraken2-build --download-taxonomy --db k2_silva_16s
kraken2-build --special silva --db k2_silva_16s
kraken2-build --build --db k2_silva_16s --threads 8

# D.	Asignación taxonómica de las muestras: 

mkdir -p kraken2_results
for f in barcode*.fastq.gz; do
  s=${f%.fastq.gz}
  kraken2 --db ~/kraken2_db/k2_silva_16s \
    --threads 8 \
    --confidence 0.1 \
    --report kraken2_results/${s}.report \
    --output kraken2_results/${s}.out \
    "$f"
  echo "OK $s"
done

# E.	Asignación taxonómica mediante la herramienta Braken: 

sudo apt install bracken

bracken-build -d ~/kraken2_db/k2_silva_16s -t 8 -k 35 -l 1500

for r in *.report; do
  s=${r%.report}
  bracken -d ~/kraken2_db/k2_silva_16s \
    -i $r \
    -o ${s}_bracken_G.txt \
    -l G \
    -r 1500
done
# F.	Descarga de la base de datos Emu desde OSF: 

pip install osfclient 
#Descarga de la base de datos, ID 56uf7, oficial de Emu: 
osf -p 56uf7 fetch osfstorage/emu-prebuilt/emu.tar.gz 
#Descomprimir:
tar -xvf emu.tar.gz
# Renombrar/colocar la DB en una ruta estable:
rm -rf emu_species_db 
mv emu emu_species_db
#Comprobar que lo anterior se ha realizado con éxito: 
ls -lh ~/emu_db/emu_species_db

# G.	Lanzamiento de Emu sobre las muestras: 
#Crear carpetas para los resultados: 
mkdir -p filtered emu_results

for fq in barcode*.fastq.gz; do 
sample="${fq%.fastq.gz}" 
echo "-> Muestra $sample procesada"

seqkit seq -m 1000 -M 2000 "$fq" -o "filtered/${sample}.len.fq.gz"

rm – rf "emu_results/$sample" 
emu abundance \ 
--type map-ont \ 
--db /home/lopezanderim/emu_db/emu_species_db \ 
--min-abundance 0 \ 
--output-dir "emu_results/$sample" \ 
--threads 8 \ 
"filtered/${sample}.len.fq.gz"
done
	#Comprobación de los resultados obtenidos *_rel-abundance.tsv: 
	ls emu_results/*/*rel-abundance.tsv | wc -l

# H.	 Cálculo de la abundancia relativa a nivel de especie: 

import pandas as pd
import os
import matplotlib.pyplot as plt

BASE_DIR=r"C:\Users\Lopezanderim\Desktop\Experimentos\Especies"
GROUPS = ["control", "gingivitis", "menor5", "mayor5"]
TOP_N = 20

rows = []

for group in GROUPS:
    group_dir = os.path.join(BASE_DIR, group)
    if not os.path.isdir(group_dir):
        print("No existe:", group_dir)
        continue

    for root, _, files in os.walk(group_dir):
        for file in files:
            if not file.endswith(".tsv"):
                continue

            path = os.path.join(root, file)

            # nombre de muestra = nombre de archivo sin extensión
            sample = os.path.splitext(file)[0]

            df = pd.read_csv(path, sep="\t")
            df.columns = [c.strip() for c in df.columns]

if "species" not in df.columns or "abundance" not in   df.columns:
                continue  # salta TSVs que no sean de abundancia

            # limpieza
 df["species"] =  df["species"].fillna("Unassigned").replace("", "Unassigned")

            # convertir a %
            df["percentage"] = df["abundance"] * 100.0

            # TOP 20 por muestra
top = df.sort_values("percentage", ascending=False).head(TOP_N).copy()

            # guardar en formato largo
            for _, r in top.iterrows():
                rows.append({
                    "group": group,
                    "sample": sample,
                    "species": r["species"],
                    "percentage": r["percentage"]})              

# dataframe final
top20_long = pd.DataFrame(rows)

if top20_long.empty:
raise FileNotFoundError("No he encontrado TSVs con columnas 'species' y 'abundance' dentro de BASE_DIR.")

# Guardar LONG
out_long = os.path.join(BASE_DIR, "Top20_long.csv")
top20_long.to_csv(out_long, index=False, encoding="utf-8-sig")

# Guardar WIDE (muestras en filas, especies en columnas)
top20_wide = top20_long.pivot_table(
    index=["group", "sample"],
    columns="species",
    values="percentage",
    aggfunc="sum",
    fill_value=0.0).reset_index()


out_wide = os.path.join(BASE_DIR, "Top20_wide.csv")
top20_wide.to_csv(out_wide, index=False, encoding="utf-8-sig")

print("Guardado:", out_long)
print("Guardado:", out_wide)
print("Filas (long):", len(top20_long), " | Columnas (wide):", top20_wide.shape)

path=r"C:\Users\Lopezanderim\Desktop\Experimentos\Especies\Top20_long.csv"
df = pd.read_csv(path)


GROUP_COLORS = {
    "control": "tab:blue",
    "gingivitis": "tab:orange",
    "menor5": "tab:green",
    "mayor5": "tab:red"}

group_map = {
    "control": "Control",
    "gingivitis": "Gingivitis",
    "menor5": "<5 mm",
    "mayor5": ">5 mm"}


for group in sorted(df["group"].unique()):

    sub = df[df["group"] == group]

    # Calcular media por especie
    mean_species = (
        sub.groupby("species")["percentage"]
        .mean()
        .sort_values(ascending=False))

    
    # Seleccionar top 20 de especies
    top = mean_species.head(TOP_N)

    # Calcular el resto de especies como Resto_lecturas
    Resto_lecturas = mean_species.iloc[TOP_N:].sum()

    # Construir el vector completo
plot_series = pd.concat([top, pd.Series({"Resto_lecturas": Resto_lecturas})])

    # Normalizar los datos para que sumen 100%
    plot_series = plot_series / plot_series.sum() * 100

    # Ordenar especies de mayor a menor en la gráfica
    plot_series = plot_series.sort_values(ascending=True)
    rename = group_map.get(group, group)
    plt.figure(figsize=(9, 7))
    plt.barh(plot_series.index,
             plot_series.values,
             color=GROUP_COLORS.get(group, "gray"))

    plt.xlim(0,55)
    plt.xlabel("Abundancia relativa media (%)")
    plt.ylabel("Especie")
plt.title(f"{rename} – Top {TOP_N} especies")
out_png = os.path.join(BASE_DIR, f"Abundancia {group} – Top   20 especies por abundancia.png") 
   	    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.tight_layout()
    plt.show()
 
# I.	 Cálculo de las diversidades alfa y beta. 
import pandas as pd
import os
import numpy as np
import seaborn as sns
import itertools
import matplotlib.pyplot as plt
from scipy.stats import entropy
from scipy.spatial.distance import pdist, squareform
from sklearn.decomposition import PCA
from scipy.stats import kruskal
import scikit_posthocs as sp
from skbio.stats.distance import permanova
from skbio.diversity import beta_diversity

base_path = r"C:\Users\Lopezanderim\Desktop\Experimentos\Especies"

all_samples = []

group_map = {
    "control": "Control",
    "gingivitis": "Gingivitis",
    "menor5": "<5 mm",
    "mayor5": ">5 mm"}


group_order = ["Control", "Gingivitis", "<5 mm", ">5 mm"]

GROUP_COLOR = {
    "Control": "tab:blue",
    "Gingivitis": "tab:orange",
    "<5 mm": "tab:green",
    ">5 mm": "tab:red"}


# Carga de datos
for group in os.listdir(base_path):
    folder = os.path.join(base_path, group)
    if not os.path.isdir(folder):
        continue

    for file in os.listdir(folder):
        if file.endswith(".tsv"):
            df = pd.read_csv(os.path.join(folder, file), sep="\t")

            sample_name = file.replace(".tsv", "")
            df["sample"] = sample_name
            df["group"] = group

            all_samples.append(df[["sample", "group", "species", "abundance"]])

full_df = pd.concat(all_samples, ignore_index=True)

wide_df = full_df.pivot_table(
    index=["sample", "group"],
    columns="species",
    values="abundance",
    fill_value=0).reset_index()


# Diversidad Alfa
alpha_results = []

for _, row in wide_df.iterrows():
    abundances = row.iloc[2:].values.astype(float)

    total = abundances.sum()
    if total == 0:
        shannon = np.nan
        simpson = np.nan
        richness = 0
    else:
        abundances = abundances / total
        shannon = entropy(abundances)
        simpson = 1 - np.sum(abundances ** 2)   # Gini-Simpson
        richness = np.sum(abundances > 0)

    alpha_results.append({
        "sample": row["sample"],
        "group": row["group"],   
        "Shannon": shannon,
        "Simpson": simpson,
        "Richness": richness})
    

alpha_df = pd.DataFrame(alpha_results)

# Asignamos nombres grupos -> leyenda
alpha_df["group"] = alpha_df["group"].map(group_map).fillna(alpha_df["group"])
alpha_df["group"] = pd.Categorical(alpha_df["group"], categories=group_order, ordered=True)


plt.figure(figsize=(8, 6))

sns.boxplot(
    data=alpha_df,
    x="group",
    y="Shannon",
    order=group_order,
    palette=GROUP_COLOR)

sns.stripplot(
    data=alpha_df,
    x="group",
    y="Shannon",
    order=group_order,
    color="black",
    alpha=0.5)

plt.xlabel("Grupo clínico")
plt.ylabel("Índice de Shannon")
plt.title("Diversidad alfa (Shannon)")
plt.tight_layout()
plt.show()

# Diversidad Beta
abundance_matrix = wide_df.iloc[:, 2:].values
distance_matrix = squareform(pdist(abundance_matrix, metric="braycurtis"))

pca = PCA(n_components=2)
coords = pca.fit_transform(distance_matrix)

beta_df = pd.DataFrame({
    "PC1": coords[:, 0],
    "PC2": coords[:, 1],
    "group": wide_df["group"].map(group_map).fillna(wide_df["group"])})

plt.figure(figsize=(8, 6))
sns.scatterplot(
    data=beta_df,
    x="PC1",
    y="PC2",
    hue="group",
    s=60,
    linewidth=0.5)

plt.xlabel("PC1")
plt.ylabel("PC2")
plt.title("Diversidad beta (Bray-Curtis)", fontsize=14)
plt.legend(title="Grupo clínico", loc="lower right")
plt.tight_layout()
plt.show()


# Estadística para divesidad alfa

def kruskal_por_grupos(df, value_col, order): #Krustal - Wallis
    series_list = []
    used_groups = []
    for g in order:
        s = df.loc[df["group"] == g, value_col].dropna()
        if len(s) > 0:
            series_list.append(s)
            used_groups.append(g)

    if len(series_list) < 2:
        return np.nan, np.nan, used_groups

    H, p = kruskal(*series_list)
    return H, p, used_groups

# 1) Shannon
H_sh, p_sh, used_sh = kruskal_por_grupos(alpha_df, "Shannon", group_order)
print("\n Alfa: Kruskal–Wallis (Shannon)")
print("Grupos usados:", used_sh) 
print("H:", H_sh)
print("p-value:", p_sh)

# 2) Simpson
H_si, p_si, used_si = kruskal_por_grupos(alpha_df, "Simpson", group_order)
print("\n Alfa: Kruskal–Wallis (Simpson)")
print("Grupos usados:", used_si)
print("H:", H_si)
print("p-value:", p_si)
resumen_grupos = alpha_df.groupby("group", observed=False)[["Shannon", "Simpson", "Richness"]].agg(["mean"])

print("\nTABLA DE DIVERSIDAD POR GRUPO")
print(resumen_grupos)

# 3) Dunn posthoc (Bonferroni)
print("\n Alfa: Posthoc Dunn (Bonferroni)")

dunn_shannon = sp.posthoc_dunn(
    alpha_df.dropna(subset=["Shannon"]),
    val_col="Shannon",
    group_col="group",
    p_adjust="bonferroni").reindex(index=group_order, columns=group_order)

print("\n Posthoc Dunn (Shannon)")
print(dunn_shannon)

dunn_simpson = sp.posthoc_dunn(
    alpha_df.dropna(subset=["Simpson"]),
    val_col="Simpson",
    group_col="group",
    p_adjust="bonferroni").reindex(index=group_order, columns=group_order)

print("\n Posthoc Dunn (Simpson)")
print(dunn_simpson)

#%% PERMANOVA
if "sample" in wide_df.columns:
    wide_df = wide_df.set_index("sample")

X_df = wide_df.select_dtypes(include=[np.number]).copy().fillna(0)
X = X_df.to_numpy()
ids = X_df.index.astype(str).tolist()

bc_dm = beta_diversity("braycurtis", X, ids=ids)

# alpha_df de antes
meta = alpha_df.set_index("sample").loc[ids]

res = permanova(bc_dm, meta["group"], permutations=999)
print("\n PERMANOVA global")
print(res)

pairwise_results = []
groups = meta["group"].unique()

for g1, g2 in itertools.combinations(groups, 2):
    sub_meta = meta[meta["group"].isin([g1, g2])]
    sub_ids = sub_meta.index.astype(str).tolist()
    sub_dm = bc_dm.filter(sub_ids)
    res_pair = permanova(sub_dm, sub_meta["group"], permutations=999)

    pairwise_results.append({
        "Comparación": f"{g1} vs {g2}",
        "Pseudo-F": res_pair["test statistic"],
        "p-valor": res_pair["p-value"]})


pairwise_df = pd.DataFrame(pairwise_results)
pairwise_df["p-valor ajustado (Bonferroni)"] = (pairwise_df["p-valor"] * len(pairwise_df)).clip(upper=1.0)
pairwise_df = pairwise_df.sort_values("p-valor ajustado (Bonferroni)")

print("\n PERMANOVA por pares (Bonferroni)")
print(pairwise_df)

res_global = permanova(bc_dm, meta["group"], permutations=999)
F = float(res_global["test statistic"])
n = int(res_global["sample size"])
g = int(res_global["number of groups"])

df_between = g - 1
df_within = n - g
r2 = (F * df_between) / (F * df_between + df_within)

print("\nR²:", r2)
print("R² (%):", r2 * 100)


# J.	 Generación de gráficas a nivel de género: 
import os
import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


base_dir = r"C:\Users\Lopezanderim\Desktop\Experimentos\Géneros"

# Mapeo nombre de subcarpeta -> etiqueta bonita en figuras
group_map = {
    "control": "Control",
    "gingivitis": "Gingivitis",
    "menor5": "<5 mm",
    "mayor5": ">5 mm"}

group_order = ["Control", "Gingivitis", "<5 mm", ">5 mm"]


rows = []

for folder, label in group_map.items():
    folder_path = os.path.join(base_dir, folder)
    files = sorted(glob.glob(os.path.join(folder_path, "*.txt")))

    for f in files:
        # ID muestra: nombre de archivo sin extensión
        sample = os.path.splitext(os.path.basename(f))[0]

        df = pd.read_csv(f, sep="\t")
        # por si vienen columnas con espacios raros
        df.columns = [c.strip() for c in df.columns]

        # Nos quedamos con lo necesario
        df = df[["name", "fraction_total_reads"]].copy()
        df["Grupo"] = label
        df["Muestra"] = sample

        rows.append(df)

all_data = pd.concat(rows, ignore_index=True)


all_data["abund_pct"] = all_data["fraction_total_reads"] * 100


mat = (all_data
       .pivot_table(index="name", columns="Muestra", values="abund_pct", aggfunc="mean")
       .fillna(0))

# metadatos para ordenar muestras por grupo
meta = all_data[["Muestra", "Grupo"]].drop_duplicates()
meta["Grupo"] = pd.Categorical(meta["Grupo"], categories=group_order, ordered=True)
meta = meta.sort_values(["Grupo", "Muestra"])
samples_ordered = meta["Muestra"].tolist()

#top 10 géneros entre todos los grupos de muestra
top10_global = (all_data
                .groupby("name")["abund_pct"]
                .mean()
                .sort_values(ascending=False)
                .head(10)
                .index)

#Heatmaps por grupo: 
#celdas vacías en gris
use_gray_for_zeros = True
cmap = plt.cm.viridis.copy()
if use_gray_for_zeros:
    cmap.set_bad(color="lightgrey")

# 1) Calcular vmin/vmax global (escala compartida)
vals_all = []
top10_by_group = {}  # guardo el top10 de cada grupo para no recalcular

for g in group_order:
    samples_g = meta.loc[meta["Grupo"] == g, "Muestra"].tolist()
    if not samples_g:
        continue

    top10_g = (all_data[all_data["Grupo"] == g]
               .groupby("name")["abund_pct"]
               .mean()
               .sort_values(ascending=False)
               .head(10).index)
    top10_by_group[g] = top10_g

    mat_g = mat.loc[top10_g, samples_g]
    if use_gray_for_zeros:
        mat_g = mat_g.replace(0, np.nan)

    vals_all.append(mat_g.values.ravel())

vals_all = np.concatenate(vals_all)
vals_all = vals_all[~np.isnan(vals_all)]
vmin_global = 0
vmax_global = np.percentile(vals_all, 99)  # robusto a outliers

# 2) Plot 4 paneles 
fig, axes = plt.subplots(1, 4, figsize=(24, 7), constrained_layout=False)

last_im = None
for i, g in enumerate(group_order):
    ax = axes[i]
    samples_g = meta.loc[meta["Grupo"] == g, "Muestra"].tolist()

    if not samples_g:
        ax.set_title(g)
        ax.axis("off")
        continue

    top10_g = top10_by_group[g]
    mat_g = mat.loc[top10_g, samples_g]
    if use_gray_for_zeros:
        mat_g = mat_g.replace(0, np.nan)

    last_im = ax.imshow(
        mat_g.values,
        aspect="auto",
        interpolation="nearest",
        cmap=cmap,
        vmin=vmin_global,
        vmax=vmax_global)

    ax.set_title(g)
    ax.set_xlabel("Muestras")

    ax.set_yticks(range(len(top10_g)))
    ax.set_yticklabels(top10_g, fontsize=7)
    ax.tick_params(axis="y", pad=2)

    ax.set_xticks(range(len(samples_g)))
    ax.set_xticklabels(samples_g, rotation=90, fontsize=7)

fig.suptitle("Heatmaps por grupo (Top 10 géneros por grupo)", y=0.98)

# deja espacio para etiquetas y para la colorbar
fig.subplots_adjust(left=0.20, right=0.88, bottom=0.28, top=0.90, wspace=0.60)

# Leyenda abundancia relativa (%)
cax = fig.add_axes([0.90, 0.28, 0.015, 0.60])
cbar = fig.colorbar(last_im, cax=cax)
cbar.set_label("Abundancia relativa (%)")

plt.savefig("Heatmaps_por_grupo_top10_generos.png", dpi=600)
plt.show()

#%% Gráfico de barras para cada grupo

mat = (all_data
       .pivot_table(index="name", columns="Muestra", values="abund_pct", aggfunc="mean")
       .fillna(0))

meta = all_data[["Muestra", "Grupo"]].drop_duplicates()


mat_top10 = mat.loc[top10_global].T
mat_top10 = mat_top10.merge(meta, left_index=True, right_on="Muestra")
# media por grupo a partir de muestras (esto da % REAL del total)
tabla_g = (mat_top10
           .groupby("Grupo")[list(top10_global)]
           .mean()
           .reindex(group_order))

#tabla top 10 generos
tabla_top10 = tabla_g[list(top10_global)].copy()

#resto de generos
tabla_top10["Otros"] = 100 - tabla_top10.sum(axis=1)


tabla_top10["Otros"] = tabla_top10["Otros"].clip(lower=0)

# orden por abundancia media, de mas (abajo) a menos (arriba), otros arriba del todo
order = tabla_top10.drop(columns=["Otros"]).mean(axis=0).sort_values(ascending=False).index.tolist()
order = order + ["Otros"] 
tabla_top10 = tabla_top10[order]


fig, ax = plt.subplots(figsize=(10, 6))
bottom = np.zeros(len(tabla_top10.index))
x = np.arange(len(tabla_top10.index))

for genus in tabla_top10.columns:
    vals = tabla_top10[genus].values
    if genus == "Otros": #para que otros aparezca en gris
        ax.bar(x, vals, bottom=bottom, label=genus, color="lightgrey")
    else:
        ax.bar(x, vals, bottom=bottom, label=genus)
    bottom += vals

ax.set_title("Top 10 géneros globales + Otros — abundancia media (%) del total por grupo")
ax.set_ylabel("Abundancia relativa media (%)")
ax.set_xticks(x)
ax.set_xticklabels(tabla_top10.index)
ax.set_ylim(0, 100)

ax.legend(title="Género", bbox_to_anchor=(1.02, 1), loc="upper left")
plt.tight_layout()
plt.savefig("barras_top10_mas_otros_por_grupo.png", dpi=300, bbox_inches="tight")
plt.show()

K.	Heatmap global: 
#%% Heatmap global

import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LogNorm


BASE_DIR = r"C:\Users\Lopezanderim\Desktop\Experimentos\Especies"


GROUPS = ["control", "gingivitis", "menor5", "mayor5"]
GROUP_LABEL = {
    "control": "Control",
    "gingivitis": "Gingivitis",
    "menor5": "<5 mm",
    "mayor5": ">5 mm"}
TOP_SPECIES = 40     
MIN_PCT = 0.0        
LOG_VMIN = 0.01      

def sample_key(name):
    # ordena "3_01" como (3,1)
    try:
        d, b = name.split("_")
        return (int(d), int(b))
    except:
        return (999, name)

def load_group_matrix(group):
    group_dir = os.path.join(BASE_DIR, group)
    files = sorted(glob.glob(os.path.join(group_dir, "**", "*.tsv"), recursive=True))
    print(group, "-> archivos:", len(files))
    if not files:
        return None

    rows = []
    for f in files:
        sample = os.path.splitext(os.path.basename(f))[0]  # "3_01"
        df = pd.read_csv(f, sep="\t")
        df.columns = [c.strip() for c in df.columns]

        if "species" not in df.columns or "abundance" not in df.columns:
            raise ValueError(f"Faltan columnas species/abundance en: {f}")

        df["species_full"] = df["species"].fillna("Unassigned").replace("", "Unassigned")
        df = df[["species_full", "abundance"]].copy()
        df["sample"] = sample
        rows.append(df)

    all_data = pd.concat(rows, ignore_index=True)

    # matriz: especies x muestras
    mat = all_data.pivot_table(index="species_full", columns="sample",
                               values="abundance", aggfunc="sum", fill_value=0.0)

    
    mx = mat.to_numpy().max()
    if mx <= 1.0:
        mat = mat * 100.0

    # ordenar columnas por día/barcode
    mat = mat.reindex(columns=sorted(mat.columns, key=sample_key))

    if MIN_PCT > 0:
        mat = mat.where(mat >= MIN_PCT, 0.0)

    return mat

# 1) Cargar matrices por grupo
mats = {}
for g in GROUPS:
    mats[g] = load_group_matrix(g)

if all(m is None for m in mats.values()):
    raise SystemExit("No se han encontrado TSVs. Revisa BASE_DIR/GROUPS y extensiones.")

# 2) Elegir Top especies globales (media entre grupos)
means = []
for g in GROUPS:
    if mats[g] is not None:
        means.append(mats[g].mean(axis=1))
global_mean = pd.concat(means, axis=1).mean(axis=1).sort_values(ascending=False)
top_species = global_mean.head(TOP_SPECIES).index.tolist()


all_pos_vals = []
for g in GROUPS:
    if mats[g] is None:
        continue
    sub = mats[g].reindex(top_species).to_numpy().flatten()
    sub = sub[~np.isnan(sub)]
    sub = sub[sub > 0]
    all_pos_vals.extend(sub.tolist())

if len(all_pos_vals) == 0:
    raise SystemExit("Todo es 0 después del filtrado. Prueba MIN_PCT=0.0 y revisa datos.")

vmax = np.percentile(all_pos_vals, 95)
vmax = max(vmax, LOG_VMIN * 10)  

# 4) Histograma
sns.set(style="white")

fig = plt.figure(figsize=(24, 12), constrained_layout=True)
gs = gridspec.GridSpec(1, 5, figure=fig, width_ratios=[1, 1, 1, 1, 0.06], wspace=0.25)

axes = [fig.add_subplot(gs[0, i]) for i in range(4)]
cax  = fig.add_subplot(gs[0, 4])  

# colormap: "no detectado" en gris
cmap = plt.cm.Reds.copy()
cmap.set_bad(color="lightgray")

norm = LogNorm(vmin=LOG_VMIN, vmax=vmax)

for i, (ax, g) in enumerate(zip(axes, GROUPS)):
    m = mats[g]
    if m is None:
        ax.set_axis_off()
        continue

    sub = m.reindex(top_species).copy()
    plot_data = sub.replace(0, np.nan)

    sns.heatmap(
        plot_data,
        ax=ax,
        cmap=cmap,
        norm=norm,
        cbar=False,
        linewidths=0.2,
        linecolor="white",
        yticklabels=(i == 0)) 
    

    ax.set_title(GROUP_LABEL.get(g, g), fontsize=20, pad=30)
    ax.set_xlabel("Muestras (día_barcode)", fontsize=10)
    ax.tick_params(axis="x", labelrotation=90, labelsize=8)

    if i == 0:
        ax.set_ylabel("Especies", fontsize=11)
        ax.tick_params(axis="y", labelsize=9)
    else:
        ax.set_ylabel("")
        ax.set_yticks([])

axes[0].set_ylabel("Especies", fontsize=11)
axes[0].tick_params(axis="y", labelsize=9)


sm = ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])
cbar = fig.colorbar(sm, cax=cax)
cbar.set_label("Abundancia relativa (%) [escala log]", fontsize=11)
fig.suptitle(f"Heatmap global, Top {TOP_SPECIES} especies", fontsize=16, y=1.02)


out_png = os.path.join(BASE_DIR, f"Heatmap global, Top {TOP_SPECIES} especies.png")
plt.savefig(out_png, dpi=300, bbox_inches="tight")
plt.show()

print("Guardado:", out_png)

# L.	Heatmap individual: 
#%% Heatmap individual de cada grupo 

import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.gridspec as gridspec
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LogNorm

base_path = r"C:/Users/Lopezanderim/Desktop/Experimentos/Especies"

GROUP_COLOR = {
    "control": "tab:blue",
    "gingivitis": "tab:orange",
    "menor5": "tab:green",
    "mayor5": "tab:red"}

groups = ["control", "gingivitis", "menor5", "mayor5"]
group_map = {
    "control": "Control",
    "gingivitis": "Gingivitis",
    "menor5": "<5 mm",
    "mayor5": ">5 mm"}

all_data = []

# Cargar todos los .tsv
for group in groups:
    group_path = os.path.join(base_path, group)
    
    for file in os.listdir(group_path):
        if file.endswith(".tsv"):
            df = pd.read_csv(os.path.join(group_path, file), sep="\t")
            
            df["sample"] = file.replace("_rel-abundance.tsv", "")
            df["group"] = group
            
            all_data.append(df)

df_all = pd.concat(all_data)
global_min = df_all["abundance"].min()
global_max = df_all["abundance"].max()

for group in groups:
    df_group = df_all[df_all["group"] == group]
    
    matrix = df_group.pivot_table(index="sample",
                                  columns="species",
                                  values="abundance",
                                  fill_value=0)
    
    top15 = matrix.mean(axis=0).sort_values(ascending=False).head(15).index
    matrix_top = matrix[top15]
    
    plt.figure(figsize=(10,6))
    sns.heatmap(matrix_top,
                cmap="viridis",
                vmin=global_min,
                vmax=global_max,
                cbar_kws={'label': 'Abundancia relativa (log10)'})
    
    rename = group_map.get(group, group)
    plt.title(f"{rename} – Heatmap Top 15 especies")
    plt.xlabel("Especie")
    plt.ylabel("Muestra (día_barcode)")
    plt.xticks(rotation=90)
    plt.tight_layout()
   out_png = os.path.join(BASE_DIR, f"Heatmap grupo {group} - Top 15 especies .png") 
#si pongo {rename} da error ya que no se puede generar un archivo con caracteres especiales
    plt.savefig(out_png, dpi=600, bbox_inches="tight")
    print("Guardado:", out_png)
    plt.show()

# M.	Gráfico de radar: 
#%% Gráfico de radar

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

BASE_DIR = r"C:\Users\Lopezanderim\Desktop\Experimentos\Especies"
GROUPS = ["control", "gingivitis", "menor5", "mayor5"]
group_map = {
    "control": "Control",
    "gingivitis": "Gingivitis",
    "menor5": "<5 mm",
    "mayor5": ">5 mm"}
TOP_N = 10

def load_group_matrix(group):
    group_dir = os.path.join(BASE_DIR, group)
    files = sorted(glob.glob(os.path.join(group_dir, "**", "*.tsv"), recursive=True))
    if not files:
        return None

    rows = []
    for f in files:
        sample = os.path.splitext(os.path.basename(f))[0]  
        df = pd.read_csv(f, sep="\t")
        df.columns = [c.strip() for c in df.columns]

        df["species_full"] = df["species"].fillna("Unassigned").replace("", "Unassigned")
        df = df[["species_full", "abundance"]]
        df["sample"] = sample
        rows.append(df)

    all_data = pd.concat(rows, ignore_index=True)
    mat = all_data.pivot_table(index="sample", columns="species_full",
                               values="abundance", aggfunc="sum", fill_value=0.0)
    return mat

# 1) Cargar matrices por grupo
group_mats = {}
for g in GROUPS:
    m = load_group_matrix(g)
    if m is None:
        print("No data for:", g)
        continue
    group_mats[g] = m

# 2) Elegir Top especies globales (promedio entre grupos)
mean_by_group = {g: group_mats[g].mean(axis=0) for g in group_mats}
global_mean = pd.concat(mean_by_group.values(), axis=1).mean(axis=1).sort_values(ascending=False)
top_species = global_mean.head(TOP_N).index.tolist()

# 3) Construir valores (media por grupo en esas especies)
values = {}
for g in group_mats:
    v = group_mats[g].reindex(columns=top_species, fill_value=0.0).mean(axis=0)
    values[g] = v.values

# 4) Radar plot
labels = top_species
N = len(labels)
angles = np.linspace(0, 2*np.pi, N, endpoint=False).tolist()
angles += angles[:1]  # cerrar el círculo

plt.figure(figsize=(10, 10))
ax = plt.subplot(111, polar=True)

for g, v in values.items():
    v = v.tolist()
    v += v[:1]
    ax.plot(angles, v, linewidth=2, color=GROUP_COLOR.get(g, None), label=group_map.get(g, g))
    ax.fill(angles, v, alpha=0.08, color=GROUP_COLOR.get(g, None))

ax.set_xticks(angles[:-1])
ax.set_xticklabels(labels, fontsize=9)  
ax.set_title(f"Gráfico de radar, Top {TOP_N} especies abundancia media por grupo", pad=20)

ax.legend(bbox_to_anchor=(1.25, 1.05), loc="upper left", frameon=False)
plt.tight_layout()

out = os.path.join(BASE_DIR, f"Gráfico de radar, Top {TOP_N} especies abundancia media por grupo.png")
plt.savefig(out, dpi=300, bbox_inches="tight")
plt.show()

print("Guardado:", out)
