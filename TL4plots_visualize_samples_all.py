#All samples
import pandas as pd
import plotly.express as px
import os

df = pd.read_csv("TL4plots.tsv", delimiter=r"\s+", engine='python')
custom_order = ["N2", "G1ko", "G5ko", "G8ko", "G10ko", "G1aa", "G5aa"]
df["sample"] = pd.Categorical(df["sample"], categories=custom_order, ordered=True)
df = df.sort_values("sample")
figallchr = px.violin(
    df, 
    y="TL", 
    x="sample", 
    color="chr_end", 
    box=True,
    hover_data=df.columns
)

figallchr.update_layout(
    yaxis_range=[0, 10000],
    margin=dict(b=200),
    xaxis_title=""
)
xaxis_categories = [s for s in custom_order if s in df["sample"].unique()]
color_categories = sorted(df["chr_end"].unique())
group_width = 0.8
n_colors = len(color_categories)
offsets = [(i - (n_colors - 1) / 2) * (group_width / n_colors) for i in range(n_colors)]
color_offset_map = dict(zip(color_categories, offsets))
export_data = []
for sample in xaxis_categories:
    for chr_end in color_categories:
        subset = df[(df["sample"] == sample) & (df["chr_end"] == chr_end)] 
        if len(subset) == 0:
            continue
        y_values = subset["TL"]
        q1 = y_values.quantile(0.25)
        median = y_values.median()
        q3 = y_values.quantile(0.75)
        std_dev = y_values.std()
        variance = y_values.var()
        if "sequence_id" in df.columns:
            n_reads = subset["sequence_id"].nunique()
        else:
            n_reads = len(subset)

        export_data.append({
            "Sample": sample, "Chromosome": chr_end,
            "N_Reads": n_reads,
            "Q1": q1, "Median": median, "Q3": q3, 
            "StdDev": std_dev, "Variance": variance
        })
        x_base = xaxis_categories.index(sample)
        x_pos = x_base + color_offset_map[chr_end]
        text_label = (f"<b>{chr_end}</b><br>"
                      f"N: {n_reads}<br>"
                      f"Q3: {q3:.0f}<br>"
                      f"Med: {median:.0f}<br>"
                      f"Q1: {q1:.0f}<br>"
                      f"SD: {std_dev:.1f}<br>"
                      f"Var: {variance:.0f}")
        figallchr.add_annotation(
            x=x_pos,        
            y=-0.05,
            yref="paper",
            text=text_label,
            showarrow=False,
            yanchor="top",
            font=dict(color="black", size=10),
            bgcolor="rgba(255,255,255,0.8)",
            bordercolor="black",
            borderwidth=1
        )
figallchr.show()
desktop = os.path.join(os.path.expanduser("~"), "Desktop")
export_df = pd.DataFrame(export_data)
txt_name = "summary_stats_samples_all.txt"
export_df.to_csv(os.path.join(desktop, txt_name), sep="\t", index=False, float_format="%.2f")
img_name = "violin_plot_samples_all.png"
figallchr.write_image(os.path.join(desktop, img_name), width=2400, height=1600, scale=2)