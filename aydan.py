#integrative scoring model
#combining 3 wetlab distinct experiments / results into one single simualtion
#embeding monte-carlo uncertainity to the model
#to show which proteins prone to create granules
#based on experimental data
from sys import version

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
interaction = [
    "KHDRBS1","FUS","MATR3","FXR1","YTHDF2",
    "SNRPD2","CELF1","MAT2A","FUBP3",
    "SMN1","PRRC2A","ZFR","CPSF7"
]

condensate = [
    "FUS","FUBP3","CELF1","FXR1","KHDRBS1",
    "MATR3","SMN1","SNRPD2","YTHDF2"
]

idr = [
    "FUS","HSPA9","FAM120A","UHRF1","CELF1"
]

pi = [
    "UHRF1","CPSF7","CHD2","SP100","FUBP3",
    "CELF1","KHDRBS1","RAVER1","YTHDF2",
    "CLK4","STT3B","FAM120A","ZFR",
    "FUS","PRRC2A","MEPCE","SLC25A5",
    "C11orf57","CDCA8","SNRPD2","SNIP1",
    "DDX31","RPL39"
]

all_proteins = sorted(set(interaction + condensate + idr + pi))

df = pd.DataFrame(index=all_proteins)

df.head()
#creating the combined df as all the values NA
df["Interaction"] = np.nan
df["Condensate"] = np.nan
df["IDR"] = np.nan
df["pI"] = np.nan

df.head()
#interaction scores
interaction_scores = {
    "KHDRBS1": 0.899,
    "FUS": 0.853,
    "MATR3": 0.832,
    "FXR1": 0.781,
    "YTHDF2": 0.748,
    "SNRPD2": 0.700,
    "CELF1": 0.663,
    "MAT2A": 0.617,
    "FUBP3": 0.492,
    "SMN1": 0.462,
    "PRRC2A": 0.452,
    "ZFR": 0.426,
    "CPSF7": 0.421
}
#adding interaction frames to the df
for protein, score in interaction_scores.items():
    df.loc[protein, "Interaction"] = score

df.head(15)
# Condensate positive proteins

condensate_positive = [
    "FUS",
    "FUBP3",
    "CELF1",
    "FXR1",
    "KHDRBS1",
    "MATR3",
    "SMN1",
    "SNRPD2",
    "YTHDF2"
]
#condensate as binary 0-1 filling
df["Condensate"] = 0

for protein in condensate_positive:
    df.loc[protein, "Condensate"] = 1

df.head(20)
## IDR positive proteins

idr_positive = [
    "FUS",
    "HSPA9",
    "FAM120A",
    "UHRF1",
    "CELF1"
]
df["IDR"] = 0

for protein in idr_positive:
    df.loc[protein, "IDR"] = 1

df.head(20)

#pI values
pI_values = {
    "UHRF1": 8.59,
    "CPSF7": 8.92,
    "CHD2": 8.87,
    "SP100": 8.84,
    "FUBP3": 8.61,
    "CELF1": 8.70,
    "KHDRBS1": 8.73,
    "RAVER1": 8.80,
    "YTHDF2": 8.32,
    "CLK4": 8.25,
    "STT3B": 8.22,
    "FAM120A": 8.20,
    "ZFR": 8.07,
    "FUS": 9.40,
    "PRRC2A": 9.25,
    "MEPCE": 9.16,
    "SLC25A5": 9.12,
    "C11orf57": 9.06,
    "CDCA8": 9.00,
    "SNRPD2": 9.00,
    "SNIP1": 8.99,
    "DDX31": 8.98,
    "RPL39": 12.05
}
#filling pIs
for protein, value in pI_values.items():
    df.loc[protein, "pI"] = value

df.head(25)
#normalisation of pIs


min_pi = df["pI"].min()
max_pi = df["pI"].max()

df["pI_norm"] = (df["pI"] - min_pi) / (max_pi - min_pi)

df.head(25)

print(df)
##decide to move w NaNs or non-NaNs
#first, we are going w non-Nas:
# model columns
model_columns = ["Interaction", "Condensate", "IDR", "pI_norm"]

# selecting non-Nans
df_complete = df.dropna(subset=model_columns).copy()

print(df_complete)
print("\nNumber of complete proteins:", len(df_complete))
print(df_complete.index.tolist())

# initial model coefficients
#we can do grid based search, but I wont use it, here is the code block:
#####grid-based start
weights = [0, 0.25, 0.50, 0.75, 1.00]
from itertools import product

weights = [0, 0.25, 0.50, 0.75, 1.00]

scenarios = []

for alpha, beta, gamma, delta in product(weights, repeat=4):

    # Hepsi sıfır olmasın
    if alpha + beta + gamma + delta == 0:
        continue

    # Normalize et
    total = alpha + beta + gamma + delta

    scenarios.append({
        "alpha": alpha / total,
        "beta": beta / total,
        "gamma": gamma / total,
        "delta": delta / total
    })

print(len(scenarios))
###grid-based end

##here we have monte-carlo, I will use it:
#creating assembly scores for 10000 different scenarios:
n_models = 10000

weights = np.random.dirichlet(np.ones(4), size=n_models)

all_results = []

for model_id, (alpha, beta, gamma, delta) in enumerate(weights):

    tmp = df_complete.copy()

    tmp["Model"] = model_id

    tmp["alpha"] = alpha
    tmp["beta"] = beta
    tmp["gamma"] = gamma
    tmp["delta"] = delta

    tmp["AssemblyScore"] = (
        alpha * tmp["Interaction"] +
        beta * tmp["Condensate"] +
        gamma * tmp["IDR"] +
        delta * tmp["pI_norm"]
    )

    all_results.append(tmp)

results_df = pd.concat(all_results)
results_df = results_df.reset_index().rename(columns={"index":"Protein"})
results_df.head()
#10000 assembly scores for 10000 scenarios were calculated
#---
#State definitions
states = [
    "Nucleus",
    "Cytoplasm",
    "Granule",
    "Stable_Granule"
]
#trasnition probabilities
transition_matrix = {
    "Nucleus": {},
    "Cytoplasm": {},
    "Granule": {},
    "Stable_Granule": {}
}
results_df["P_assembly"] = results_df["AssemblyScore"]


#only one protein check
protein = results_df.iloc[0]

P = [
    [1 - protein["P_assembly"], protein["P_assembly"], 0, 0],
    [0, 1 - protein["P_assembly"], protein["P_assembly"], 0],
    [0, 0, 1 - protein["P_assembly"], protein["P_assembly"]],
    [0, 0, 0, 1]
]

print(P)
#all probs
all_transition_matrices = []
for _, protein in results_df.iterrows():

    P = [
        [1 - protein["P_assembly"], protein["P_assembly"], 0, 0],
        [0, 1 - protein["P_assembly"], protein["P_assembly"], 0],
        [0, 0, 1 - protein["P_assembly"], protein["P_assembly"]],
        [0, 0, 0, 1]
    ]

    all_transition_matrices.append(P)

#initial state nucleus 1 others 0
initial_state = [1, 0, 0, 0]

######
#first protein time array
import numpy as np

P = np.array(all_transition_matrices[0])

state = np.array(initial_state)

next_state = state @ P

print(next_state)
state = np.array(initial_state)

for t in range(10):
    state = state @ P
    print(f"Step {t+1}: {state}")
import matplotlib.pyplot as plt
import numpy as np

P = np.array(all_transition_matrices[0])

state = np.array(initial_state)

trajectory = [state.copy()]

for t in range(10):
    state = state @ P
    trajectory.append(state.copy())

trajectory = np.array(trajectory)

states = ["Nucleus", "Cytoplasm", "Granule", "Stable Granule"]

plt.figure(figsize=(8,5))

for i in range(4):
    plt.plot(
        trajectory[:, i],
        marker="o",
        linewidth=2,
        label=states[i]
    )

plt.xlabel("Time step")
plt.ylabel("Probability")
plt.title("Markov simulation of the first protein")
plt.xticks(range(11))
plt.ylim(0, 1.05)
plt.legend()
plt.grid(True)

plt.show()
####

#creating a general frame

# ==========================
# Markov simulation for ALL proteins
# ==========================

simulation_results = []

n_steps = 10
initial_state = np.array([1, 0, 0, 0])

for _, protein in results_df.iterrows():

    P = np.array([
        [1 - protein["P_assembly"], protein["P_assembly"], 0, 0],
        [0, 1 - protein["P_assembly"], protein["P_assembly"], 0],
        [0, 0, 1 - protein["P_assembly"], protein["P_assembly"]],
        [0, 0, 0, 1]
    ])

    state = initial_state.copy()

    for step in range(n_steps):
        state = state @ P

    simulation_results.append({
        "Protein": protein["Protein"],
        "Model": protein["Model"],
        "AssemblyScore": protein["AssemblyScore"],
        "Final_Nucleus": state[0],
        "Final_Cytoplasm": state[1],
        "Final_Granule": state[2],
        "Final_StableGranule": state[3]
    })

simulation_results = pd.DataFrame(simulation_results)

print(simulation_results.head())
print(simulation_results.shape)

protein_summary = (
    simulation_results
    .groupby("Protein")
    .agg(
        Mean_Assembly=("AssemblyScore", "mean"),
        SD_Assembly=("AssemblyScore", "std"),
        Mean_Stable=("Final_StableGranule", "mean"),
        SD_Stable=("Final_StableGranule", "std"),
        Mean_Granule=("Final_Granule", "mean"),
        Mean_Cytoplasm=("Final_Cytoplasm", "mean"),
        Mean_Nucleus=("Final_Nucleus", "mean")
    )
    .sort_values("Mean_Stable", ascending=False)
)

print(protein_summary)

####the results of first summary
import os
import matplotlib.pyplot as plt

# ======================================
# Output folder
# ======================================

output_dir = "/Users/lemannur/Desktop/aydan"
os.makedirs(output_dir, exist_ok=True)

# ======================================
# Save summary table
# ======================================

protein_summary.to_excel(
    os.path.join(output_dir, "Protein_Summary.xlsx")
)

protein_summary.to_csv(
    os.path.join(output_dir, "Protein_Summary.csv")
)

# ======================================
# Figure 1
# Mean Stable Granule Probability
# ======================================

plt.figure(figsize=(9,6))

protein_summary["Mean_Stable"].sort_values().plot(
    kind="barh",
    edgecolor="black"
)

plt.xlabel("Mean Stable Granule Probability")
plt.ylabel("Protein")
plt.title("Average Stable Granule Probability Across 10,000 Monte Carlo Models")

plt.tight_layout()

plt.savefig(
    os.path.join(output_dir, "Mean_StableGranule.png"),
    dpi=300
)

plt.show()

# ======================================
# Figure 2
# Mean Assembly Score
# ======================================

plt.figure(figsize=(9,6))

protein_summary["Mean_Assembly"].sort_values().plot(
    kind="barh",
    edgecolor="black"
)

plt.xlabel("Mean Assembly Score")
plt.ylabel("Protein")
plt.title("Average Assembly Score Across 10,000 Monte Carlo Models")

plt.tight_layout()

plt.savefig(
    os.path.join(output_dir, "Mean_AssemblyScore.png"),
    dpi=300
)

plt.show()

print("Results saved to:")
print(output_dir)

####
#merging results

merged = simulation_results.merge(
    results_df[["Protein","Model","alpha","beta","gamma","delta"]],
    on=["Protein","Model"]
)

print(merged.head())
corr = merged[
    ["alpha","beta","gamma","delta","Final_StableGranule"]
].corr()

print(corr["Final_StableGranule"])
import matplotlib.pyplot as plt
import os

output_dir = "/Users/lemannur/Desktop/aydan"

corr_values = corr.loc[
    ["alpha","beta","gamma","delta"],
    "Final_StableGranule"
]

plt.figure(figsize=(6,4))

corr_values.plot(
    kind="bar",
    edgecolor="black"
)

plt.ylabel("Correlation with Stable Granule")
plt.title("Sensitivity Analysis")

plt.tight_layout()

plt.savefig(
    os.path.join(output_dir, "Sensitivity_Analysis.png"),
    dpi=300
)

plt.show()

#what we see with this model:
# ============================================================
# Summary of the computational framework
# ============================================================
# This workflow integrates three independent experimental
# datasets (protein-protein interaction, condensate localization,
# and intrinsic disorder regions (IDRs)), together with protein
# isoelectric point (pI), into a unified computational model.
#
# Monte Carlo simulations were performed to account for uncertainty
# in the relative contribution of each feature by generating
# 10,000 different weighting scenarios. The resulting Assembly
# Scores were subsequently used in a Markov model to simulate the
# dynamic transition of proteins through four cellular states:
# Nucleus → Cytoplasm → Granule → Stable Granule.
#
# The framework ranks proteins according to their predicted
# granule-forming potential, estimates stable granule formation
# probabilities, and evaluates the relative influence of each
# biological feature through sensitivity analysis. Overall,
# the model provides an integrative computational framework for
# predicting HuR-associated granule assembly based on multiple
# complementary experimental datasets.
# ============================================================

# ============================================================
# Main findings
# ============================================================
# The integrated computational framework successfully combined
# protein-protein interaction, condensate localization, IDR,
# and pI information to predict HuR-associated granule assembly.
#
# Across 10,000 Monte Carlo simulations:
# - FUS consistently exhibited the highest assembly score and
#   stable granule formation probability.
# - CELF1 ranked second, followed by KHDRBS1, SNRPD2, and YTHDF2.
# - ZFR showed the lowest predicted assembly potential.
#
# Assembly scores closely mirrored stable granule probabilities,
# indicating that proteins with higher assembly potential were
# also more likely to form stable granules.
#
# Sensitivity analysis indicated that protein-protein interaction
# was the strongest contributor to granule formation, while
# condensate localization showed a weaker positive contribution.
# The apparent negative contributions of IDR and pI should be
# interpreted cautiously because of the limited dataset and the
# dependency among Monte Carlo weight parameters.
#
# Overall, this framework provides an integrated computational
# approach for prioritizing proteins according to their predicted
# granule assembly potential and identifying the biological
# features that most strongly influence this process.
# ============================================================


###figures
import matplotlib.pyplot as plt

# Bubble size (proportined w Assembly Score )
bubble_size = protein_summary["Mean_Assembly"] * 1800

plt.figure(figsize=(9,7))

plt.scatter(
    protein_summary["Mean_Assembly"],
    protein_summary["Mean_Stable"],
    s=bubble_size,
    alpha=0.75,
    edgecolor="black"
)

# Protein isimleri
for protein, row in protein_summary.iterrows():
    plt.text(
        row["Mean_Assembly"] + 0.01,
        row["Mean_Stable"],
        protein,
        fontsize=10
    )

plt.xlabel("Mean Assembly Score", fontsize=13)
plt.ylabel("Mean Stable Granule Probability", fontsize=13)
plt.title("Protein Ranking by Assembly Potential", fontsize=16)

plt.grid(alpha=0.3)

plt.tight_layout()
plt.savefig(f"{output_dir}/BubblePlot_Assembly_vs_Stable.png", dpi=300)
plt.show()
####

##another version:
import matplotlib.pyplot as plt

# Interaction değerlerini protein_summary'ye ekle
protein_summary_plot = protein_summary.copy()
protein_summary_plot["Interaction"] = df_complete["Interaction"]

# Bubble size
bubble_size = protein_summary_plot["Mean_Assembly"] * 1800

plt.figure(figsize=(9,7))

scatter = plt.scatter(
    protein_summary_plot["Mean_Assembly"],
    protein_summary_plot["Mean_Stable"],
    s=bubble_size,
    c=protein_summary_plot["Interaction"],
    cmap="viridis",
    edgecolor="black",
    linewidth=1,
    alpha=0.85
)

for protein, row in protein_summary_plot.iterrows():
    plt.text(
        row["Mean_Assembly"]+0.005,
        row["Mean_Stable"]+0.005,
        protein,
        fontsize=10
    )

plt.xlabel("Mean Assembly Score", fontsize=13)
plt.ylabel("Stable Granule Probability", fontsize=13)
plt.title("Integrated Prediction of HuR Granule Assembly", fontsize=15)

plt.colorbar(scatter, label="Interaction Score")

plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(f"{output_dir}/Integrated_BubblePlot.png", dpi=300)
plt.show()

##heatmap
import pandas as pd
import matplotlib.pyplot as plt

# Sonuç tablosu
heatmap_df = protein_summary.copy()

# Deneysel özellikleri ekle
heatmap_df["Interaction"] = df_complete["Interaction"]
heatmap_df["Condensate"] = df_complete["Condensate"]
heatmap_df["IDR"] = df_complete["IDR"]
heatmap_df["pI"] = df_complete["pI_norm"]

# Gösterilecek sütunlar
heatmap_df = heatmap_df[
    [
        "Interaction",
        "Condensate",
        "IDR",
        "pI",
        "Mean_Assembly",
        "Mean_Stable"
    ]
]

# Stable Granule'a göre sırala
heatmap_df = heatmap_df.sort_values("Mean_Stable", ascending=False)

plt.figure(figsize=(8,6))

plt.imshow(
    heatmap_df,
    aspect="auto",
    cmap="viridis"
)

plt.colorbar(label="Normalized value")

plt.xticks(
    range(len(heatmap_df.columns)),
    heatmap_df.columns,
    rotation=45,
    ha="right"
)

plt.yticks(
    range(len(heatmap_df.index)),
    heatmap_df.index
)

plt.title("Integrated Protein Feature Heatmap")

plt.tight_layout()

plt.savefig(
    f"{output_dir}/Integrated_Heatmap.png",
    dpi=300
)

plt.show()


####
#network diagram
import networkx as nx
import matplotlib.pyplot as plt

G = nx.DiGraph()

# Nodes
nodes = [
    "Protein\nInteraction",
    "Condensate\nLocalization",
    "IDR",
    "Assembly\nScore",
    "Stable\nGranule\nProbability"
]

G.add_nodes_from(nodes)

# Edges
G.add_edge("Protein\nInteraction", "Assembly\nScore")
G.add_edge("Condensate\nLocalization", "Assembly\nScore")
G.add_edge("IDR", "Assembly\nScore")
G.add_edge("Assembly\nScore", "Stable\nGranule\nProbability")

# Positions
pos = {
    "Protein\nInteraction": (0,2),
    "Condensate\nLocalization": (0,1),
    "IDR": (0,0),
    "Assembly\nScore": (2,1),
    "Stable\nGranule\nProbability": (4,1)
}

plt.figure(figsize=(10,4))

nx.draw_networkx_nodes(
    G,
    pos,
    node_size=4500,
    node_color="lightsteelblue",
    edgecolors="black"
)

nx.draw_networkx_labels(
    G,
    pos,
    font_size=11,
    font_weight="bold"
)

nx.draw_networkx_edges(
    G,
    pos,
    arrows=True,
    arrowsize=25,
    width=2
)

plt.axis("off")
plt.title("Integrated Computational Framework")

plt.tight_layout()
plt.savefig(f"{output_dir}/Workflow_Diagram.png", dpi=300)
plt.show()
