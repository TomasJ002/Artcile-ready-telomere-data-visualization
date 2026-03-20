import pandas as pd
import plotly.express as px
import os

df = pd.read_csv("TL4plots.txt", delimiter=r"\s+", engine='python')
target_order = ["N2", "G1ko", "G5ko", "G8ko", "G10ko", "G1aa", "G5aa"]
target_chromosome_end = "right_X"

df_filter = df[df["chr_end"] == target_chromosome_end].copy()
df_filter['sample'] = pd.Categorical(df_filter['sample'], categories=target_order, ordered=True)
df_filter = df_filter.sort_values("sample")

fig_single = px.violin(df_filter, y="TL", x="chr_end", color="sample", box=True,
          category_orders={"sample": target_order})

fig_single.update_layout(yaxis_range=[0, 10000], margin=dict(b=250), xaxis_title="")

samples = [s for s in target_order if s in df_filter["sample"].unique()]
group_width = 0.8
n_samples = len(samples)
offsets = [(i - (n_samples - 1) / 2) * (group_width / n_samples) for i in range(n_samples)]
sample_offset_map = dict(zip(samples, offsets))

export_data = []
for sample in samples:
    subset = df_filter[df_filter["sample"] == sample]
    if subset.empty: continue

    n_reads = subset["sequence_id"].nunique() if "sequence_id" in df_filter.columns else len(subset)
    y_values = subset["TL"]
    q1 = y_values.quantile(0.25)
    median = y_values.median()
    q3 = y_values.quantile(0.75)
    std_dev = y_values.std()
    variance = y_values.var()

    export_data.append({
        "Chromosome": target_chromosome_end, "Sample": sample, "n_reads": n_reads,
        "Q1": q1, "Median": median, "Q3": q3, "StdDev": std_dev, "Variance": variance
    })

    x_pos = 0 + sample_offset_map[sample]
    text_label = (f"<b>{sample}</b><br>n: {n_reads}<br>Q3: {q3:.0f}<br>Med: {median:.0f}<br>Q1: {q1:.0f}<br>SD: {std_dev:.1f}")

    fig_single.add_annotation(
        x=x_pos, y=-0.15, yref="paper", text=text_label, showarrow=False,
        yanchor="top", font=dict(size=8), bgcolor="white", bordercolor="black"
    )

fig_single.show()
desktop = os.path.join(os.path.expanduser("~"), "Desktop")
export_df = pd.DataFrame(export_data)
txt_name = f"summary_stats_{target_chromosome_end}.txt"
export_df.to_csv(os.path.join(desktop, txt_name), sep="\t", index=False, float_format="%.2f")

img_name = f"violin_plot_{target_chromosome_end}.png"
fig_single.write_image(os.path.join(desktop, img_name), width=1200, height=800, scale=2)

print(f"Files saved: {txt_name} and {img_name}")