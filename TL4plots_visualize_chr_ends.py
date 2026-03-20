import pandas as pd
import plotly.express as px
import os

df = pd.read_csv("TL4plots.tsv", delimiter=r"\s+", engine='python')
target_chromosome_end = "left_X"
df_filter = df[df["chr_end"] == target_chromosome_end]
figallchr = px.violin(
    df_filter, 
    y="TL", 
    x="chr_end", 
    color="sample", 
    box=True,
    hover_data=df_filter.columns
)
figallchr.update_layout(
    yaxis_range=[0, 10000],
    margin=dict(b=180),
    xaxis_title="" 
)
xaxis_categories = sorted(df_filter["chr_end"].unique())
samples = sorted(df_filter["sample"].unique())
group_width = 0.8
n_samples = len(samples)
offsets = [(i - (n_samples - 1) / 2) * (group_width / n_samples) for i in range(n_samples)]
sample_offset_map = dict(zip(samples, offsets))
export_data = []
for x_cat in xaxis_categories:
    for sample in samples:
        subset = df_filter[(df_filter["chr_end"] == x_cat) & (df_filter["sample"] == sample)] 
        if len(subset) == 0:
            continue
        y_values = subset["TL"]
        q1 = y_values.quantile(0.25)
        median = y_values.median()
        q3 = y_values.quantile(0.75)
        std_dev = y_values.std()
        variance = y_values.var()
        export_data.append({
            "Chromosome": x_cat, "Sample": sample,
            "Q1": q1, "Median": median, "Q3": q3, 
            "StdDev": std_dev, "Variance": variance
        })
        x_base = xaxis_categories.index(x_cat)
        x_pos = x_base + sample_offset_map[sample]
        text_label = (f"Q3: {q3:.0f}<br>"
                        f"Med: {median:.0f}<br>"
                        f"Q1: {q1:.0f}<br>"
                        f"SD: {std_dev:.1f}<br>"
                        f"Var: {variance:.1f}")
        figallchr.add_annotation(
            x=x_pos,        
            y=-0.12,
            yref="paper",
            text=text_label,
            showarrow=False,
            yanchor="top",
            font=dict(color="black", size=8),
            bgcolor="rgba(255,255,255,0.8)",
            bordercolor="black",
            borderwidth=1
        )

    figallchr.show()
    desktop = os.path.join(os.path.expanduser("~"), "Desktop")
    export_df = pd.DataFrame(export_data)
    txt_name = f"summary_stats_{target_chromosome_end}.txt"
    export_df.to_csv(os.path.join(desktop, txt_name), sep="\t", index=False, float_format="%.2f")
    img_name = f"violin_plot_{target_chromosome_end}.png"
    figallchr.write_image(os.path.join(desktop, img_name), width=1200, height=800, scale=2)
    print(f"Files saved: {txt_name} and {img_name}")