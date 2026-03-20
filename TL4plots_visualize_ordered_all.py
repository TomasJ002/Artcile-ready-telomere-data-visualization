import pandas as pd
import plotly.express as px
import os

df = pd.read_csv("TL4plots.txt", delimiter=r"\s+", engine='python')
target_order = ["N2", "G1ko", "G5ko", "G8ko", "G10ko", "G1aa", "G5aa"]

df['sample'] = pd.Categorical(df['sample'], categories=target_order, ordered=True)
df = df.sort_values(["chr_end", "sample"])

figallchr = px.violin(df, y="TL", x="chr_end", color="sample", box=True,
          hover_data=df.columns, category_orders={"sample": target_order})

figallchr.update_layout(yaxis_range=[0, 10000], margin=dict(b=250), xaxis_title="Chromosome End")

xaxis_categories = sorted(df["chr_end"].unique().tolist())
samples = target_order
group_width = 0.8
n_samples = len(samples)
offsets = [(i - (n_samples - 1) / 2) * (group_width / n_samples) for i in range(n_samples)]
sample_offset_map = dict(zip(samples, offsets))

export_data = []

for x_cat in xaxis_categories:
    for sample in samples:
        subset = df[(df["chr_end"] == x_cat) & (df["sample"] == sample)] 
        if subset.empty:
            continue
            
        n_reads = subset["sequence_id"].nunique() if "sequence_id" in df.columns else len(subset)
        
        y_values = subset["TL"]
        q1 = y_values.quantile(0.25)
        median = y_values.median()
        q3 = y_values.quantile(0.75)
        std_dev = y_values.std()
        variance = y_values.var()

        export_data.append({
            "Chromosome": x_cat, "Sample": sample, "N_Reads": n_reads,
            "Q1": q1, "Median": median, "Q3": q3, "StdDev": std_dev, "Variance": variance
        })

        x_base = xaxis_categories.index(x_cat)
        x_pos = x_base + sample_offset_map[sample]
        
        text_label = (f"<b>{sample}</b><br>"
                      f"n: {n_reads}<br>"
                      f"Q3: {q3:.0f}<br>"
                      f"Med: {median:.0f}<br>"
                      f"Q1: {q1:.0f}<br>"
                      f"SD: {std_dev:.1f}")

        figallchr.add_annotation(
            x=x_pos, y=-0.15, yref="paper", text=text_label, showarrow=False,
            yanchor="top", font=dict(size=7), bgcolor="white", bordercolor="black"
        )

figallchr.show()
desktop = os.path.join(os.path.expanduser("~"), "Desktop")
export_df = pd.DataFrame(export_data)
txt_name = f"summary_stats_all.txt"
export_df.to_csv(os.path.join(desktop, txt_name), sep="\t", index=False, float_format="%.2f")
img_name = f"violin_plot_all.png"
figallchr.write_image(os.path.join(desktop, img_name), width=2400, height=1600, scale=2)