

import streamlit as st
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go

from pathlib import Path
from Bio import SeqIO
# =========================================================
# FORCE BLACK TEXT ON COLORED / HIGHLIGHTED BLOCKS
# =========================================================

st.markdown("""
<style>

/* Alert boxes: info, success, warning, error */
div[data-testid="stAlert"],
div[data-testid="stAlert"] * {
    color: white !important;
    -webkit-text-fill-color: white !important;
}

/* Colored backgrounds and highlighted containers */
div[data-testid="stAlert"],
div[data-testid="stNotification"],
div[data-testid="stMarkdownContainer"] div[style*="background"],
div[style*="background-color"],
div[style*="background:"] {
    color: white !important;
}

/* All text inside colored/highlighted blocks */
div[style*="background-color"] *,
div[style*="background:"] *,
div[data-testid="stNotification"] *,
div[data-testid="stAlert"] * {
    color: white !important;
    -webkit-text-fill-color: white !important;
}

/* Markdown text inside highlighted areas */
div[style*="background-color"] p,
div[style*="background-color"] span,
div[style*="background-color"] strong,
div[style*="background-color"] li {
    color: white !important;
    -webkit-text-fill-color: white !important;
}

</style>
""", unsafe_allow_html=True)

# ==========================================
# PROJECT DATA FILE PATHS
# ==========================================

DATA_DIR = Path(__file__).parent / "data"

DENGUE_FASTA = DATA_DIR / "Dengue FASTA file.txt"
ZIKA_FASTA = DATA_DIR / "Zika FASTA file.txt"

CANDIDATE_FASTA = DATA_DIR / "dengue_candidate_regions.fasta"
MASTER_CSV = DATA_DIR / "candidate_region_master_comparison.csv"

BLAST_ZIKA = DATA_DIR / "candidate_regions_vs_zika.txt"
BLAST_HUMAN = DATA_DIR / "candidate_regions_vs_human.txt"

GENBANK_FILE = DATA_DIR / "sequence.gb"
# =========================================================
# PAGE CONFIG
# =========================================================
st.set_page_config(
    page_title="Dengue Genome Explorer",
    page_icon="🧬",
    layout="wide"
)
# ==========================================
# LOAD REAL PROJECT DATA
# ==========================================

def clean_fasta_file(file_path):
    with open(file_path, "r", encoding="utf-8") as f:
        lines = f.readlines()

    cleaned_lines = []

    for line in lines:
        stripped = line.strip()

        if not stripped:
            continue

        if stripped.startswith("#") or stripped.startswith(";") or stripped.startswith("!"):
            continue

        cleaned_lines.append(stripped)

    return "\n".join(cleaned_lines)


try:
    dengue_text = clean_fasta_file(DENGUE_FASTA)
    zika_text = clean_fasta_file(ZIKA_FASTA)
    candidate_text = clean_fasta_file(CANDIDATE_FASTA)

    from io import StringIO

    dengue_record = SeqIO.read(StringIO(dengue_text), "fasta")
    zika_record = SeqIO.read(StringIO(zika_text), "fasta")

    dengue_sequence = str(dengue_record.seq)
    zika_sequence = str(zika_record.seq)

    dengue_length = len(dengue_sequence)
    zika_length = len(zika_sequence)

    candidate_records = list(
        SeqIO.parse(StringIO(candidate_text), "fasta")
    )

    master_df = pd.read_csv(MASTER_CSV)

    data_loaded = True

except Exception as e:
    data_loaded = False
    data_error = str(e)
# ==========================================
# DATA LOADING STATUS
# ==========================================

if data_loaded:
    st.sidebar.markdown(
    "<p style='color: black; font-weight: bold;'>Project files </p>",
    unsafe_allow_html=True
)

    st.sidebar.write("Dengue length:", dengue_length, "bp")
    st.sidebar.write("Zika length:", zika_length, "bp")
    st.sidebar.write("Candidate sequences:", len(candidate_records))
    st.sidebar.write("Master CSV rows:", len(master_df))

else:
    st.sidebar.error("Data loading error")
    st.sidebar.write(data_error)
# =========================================================
# STYLING
# =========================================================
st.markdown("""
<style>
.stApp {
    background: linear-gradient(135deg, #0b1120, #101a2c);
    color: #e6edf7;
}
.block-container {
    padding-top: 1.7rem;
    padding-bottom: 2rem;
}
section[data-testid="stSidebar"] {
    background-color: #0d1626;
    border-right: 1px solid #24334a;
}
section[data-testid="stSidebar"] p,
section[data-testid="stSidebar"] label {
    color: #d5dfed !important;
}
h1, h2, h3 {
    color: #e8f3ff !important;
}
p, li {
    color: #cbd5e1;
}
div[data-testid="stMetric"] {
    background: linear-gradient(135deg, #14243a, #172a3c);
    border: 1px solid #263c53;
    padding: 16px;
    border-radius: 12px;
}
div[data-testid="stMetricLabel"] {
    color: #9fb3ca !important;
}
div[data-testid="stMetricValue"] {
    color: #53d6c5 !important;
}
div[data-testid="stAlert"] {
    background-color: #142238 !important;
    border: 1px solid #2e8e91 !important;
    border-radius: 12px !important;
}
div[data-testid="stAlert"] p,
div[data-testid="stAlert"] span {
    color: #DCE8F5 !important;
}
div[data-testid="stAlert"] svg {
    color: #45D6C5 !important;
}
div[data-testid="stDataFrame"] {
    border: 1px solid #263a56;
    border-radius: 12px;
    overflow: hidden;
}
.stButton button,
.stDownloadButton button {
    border-radius: 9px;
    border: 1px solid #2e8e91;
    background-color: #173b4c;
    color: white;
}
.stButton button:hover,
.stDownloadButton button:hover {
    border-color: #45d6c5;
    background-color: #205466;
    color: white;
}
hr {
    border-color: #263a56;
}
</style>
""", unsafe_allow_html=True)

# =========================================================
# PROJECT DATA
# =========================================================
data = {
    "Region": ["R1", "R2", "R3", "R4", "R5", "R6", "R7"],
    "Start": [1, 1064, 3128, 3483, 5917, 6221, 10127],
    "End": [954, 3008, 3278, 5094, 6109, 8910, 10736],
    "Length": [954, 1945, 151, 1612, 193, 2690, 610],
    "GC%": [47.59, 46.22, 42.38, 45.78, 45.60, 46.28, 49.67],
    "N": [3, 0, 0, 0, 0, 0, 0],
    "Zika_Length": [30, 94, 11, 24, 26, 63, 73],
    "Zika_Identity": [86.667, 73.404, 100.0, 87.5, 92.308, 82.54, 87.671],
    "Human_Length": [43, 40, 35, 41, 26, 46, 49],
    "Human_Identity": [83.721, 85.0, 85.714, 85.366, 92.308, 84.783, 81.633],
    "Annotation": [
        "5′ UTR, Capsid, prM/M, start of E",
        "Envelope (E), NS1",
        "NS1",
        "NS2A, NS2B, NS3",
        "NS3",
        "NS3, NS4A, 2K, NS4B, NS5",
        "NS5, 3′ UTR"
    ]
}
df = pd.DataFrame(data)

# =========================================================
# SIDEBAR NAVIGATION
# =========================================================
st.sidebar.markdown("## 🧬 DGE")
st.sidebar.caption("Dengue Genome Explorer")
st.sidebar.markdown("---")

page = st.sidebar.radio(
    "NAVIGATION",
    ["Dashboard", "Genome Browser", "Candidate Explorer", "Results Table"]
)

st.sidebar.markdown("---")
st.sidebar.caption("Comparative Bioinformatics Project")
st.sidebar.caption("Offline analysis interface")

# =========================================================
# HEADER
# =========================================================
st.markdown("""
# 🧬 Dengue Genome Explorer
### Comparative Genomic Analysis Platform
""")

st.markdown(
    "Explore genomic regions, sequence properties, annotations, "
    "and comparative alignment results."
)
st.markdown("---")

# =========================================================
# DASHBOARD
# =========================================================
if page == "Dashboard":

    st.markdown("## Analysis Overview")

    c1, c2, c3, c4 = st.columns(4)

    total_candidate_bp = sum(len(record.seq) for record in candidate_records)

    c1.metric("Reference Genome", "DENV-1")
    c2.metric("Genome Length", f"{dengue_length:,} bp")
    c3.metric("Candidate Regions", len(candidate_records))
    c4.metric("Total Candidate Length", f"{total_candidate_bp:,} bp")

    st.markdown("### Project Information")

    col1, col2 = st.columns(2)

    with col1:
        st.markdown("#### Reference Sequences")
        st.markdown("""
        - **Dengue:** Dengue virus 1 Hawaii
        - **Zika:** MR 766
        - **Human:** GRCh38
        - **Method:** Local BLASTn comparison
        """)

    with col2:
        st.markdown("#### Analysis Workflow")
        st.markdown("""
        1. Reference sequence collection
        2. Comparative sequence alignment
        3. Candidate region extraction
        4. Sequence quality analysis
        5. Genome annotation mapping
        6. Comparative result visualization
        """)
    st.markdown("### Candidate Region Lengths")

    # Generate chart data from actual candidate FASTA records
    df = pd.DataFrame({
        "Region": [f"R{i+1}" for i in range(len(candidate_records))],
        "Length": [len(record.seq) for record in candidate_records]
    })

    dashboard_colors = [
        "#45D6C5", "#80C9F8", "#F4A261",
        "#F7A8B8", "#B39DDB", "#79E6A8", "#FFB347"
    ]

    fig = px.bar(
        df,
        x="Region",
        y="Length",
        color="Region",
        text="Length",
        color_discrete_sequence=dashboard_colors,
        labels={
            "Length": "Length (bp)",
            "Region": "Candidate Region"
        }
    )

    fig.update_layout(
        template="plotly_dark",
        paper_bgcolor="#0b1120",
        plot_bgcolor="#0b1120",
        height=480,
        showlegend=True,
        legend=dict(
            font=dict(color="white", size=16),
            bgcolor="#0b1120"
        ),
        xaxis=dict(
            tickfont=dict(color="#FFFFFF", size=16),
            title_font=dict(color="#FFFFFF"),
            showticklabels=True
        ),
        yaxis=dict(
            tickfont=dict(color="yellow", size=12),
            title_font=dict(color="white")
        ),
        margin=dict(l=60, r=30, t=40, b=70)
    )

    fig.update_traces(
        textposition="outside",
        textfont=dict(color="white", size=13)
    )

    st.plotly_chart(fig, use_container_width=True)

    st.info(
        "This application presents exploratory computational comparisons. "
        "Candidate regions are not experimentally validated diagnostic targets."
    )

# =========================================================
# GENOME BROWSER
# =========================================================
elif page == "Genome Browser":

    st.markdown("## Genome Browser")
    st.write(
        "Explore Dengue virus 1 genomic features and the locations "
        "of candidate regions R1–R7."
    )

    features = [
        ("5′ UTR", 1, 95),
        ("Capsid", 96, 437),
        ("prM", 438, 935),
        ("M", 711, 935),
        ("Envelope (E)", 936, 2420),
        ("NS1", 2421, 3476),
        ("NS2A", 3477, 4130),
        ("NS2B", 4131, 4520),
        ("NS3", 4521, 6377),
        ("NS4A", 6378, 6758),
        ("2K", 6759, 6827),
        ("NS4B", 6828, 7574),
        ("NS5", 7575, 10271),
        ("3′ UTR", 10275, 10736)
    ]

    feature_df = pd.DataFrame(
        features,
        columns=["Feature", "Start", "End"]
    )
    feature_df["Length"] = feature_df["End"] - feature_df["Start"] + 1

    candidate_df = pd.DataFrame({
        "Region": ["R1", "R2", "R3", "R4", "R5", "R6", "R7"],
        "Start": [1, 1064, 3128, 3483, 5917, 6221, 10127],
        "End": [954, 3008, 3278, 5094, 6109, 8910, 10736],
        "GC%": [47.59, 46.22, 42.38, 45.78, 45.60, 46.28, 49.67],
        "Annotation": [
            "5′ UTR, Capsid, prM/M, Envelope",
            "Envelope, NS1",
            "NS1",
            "NS2A, NS2B, NS3",
            "NS3",
            "NS3, NS4A, 2K, NS4B, NS5",
            "NS5, 3′ UTR"
        ]
    })

    candidate_df["Length"] = candidate_df["End"] - candidate_df["Start"] + 1

    fig = go.Figure()

    feature_colors = [
        "#58c4c4", "#48a9b5", "#4997b9", "#79c5a5",
        "#4c86c6", "#62a6d6", "#4bb5a5", "#6ac6b5",
        "#4d8cbf", "#77b7ce", "#87c9ba", "#539fb7",
        "#4d85b8", "#79c5a5"
    ]

    # Genome feature bars
    for i, feature in feature_df.iterrows():

        fig.add_trace(go.Bar(
            x=[feature["Length"]],
            base=[feature["Start"] - 1],
            y=[feature["Feature"]],
            orientation="h",
            name=feature["Feature"],
            marker_color=feature_colors[i],
            width=0.65,
            customdata=[[
                feature["Start"],
                feature["End"],
                feature["Length"]
            ]],
            hovertemplate=(
                "<b>%{y}</b><br>"
                "Start: %{customdata[0]} bp<br>"
                "End: %{customdata[1]} bp<br>"
                "Length: %{customdata[2]} bp"
                "<extra></extra>"
            ),
            showlegend=False
        ))

    # Candidate region bars
    for _, region in candidate_df.iterrows():

        fig.add_trace(go.Bar(
            x=[region["Length"]],
            base=[region["Start"] - 1],
            y=[region["Region"]],
            orientation="h",
            name=region["Region"],
            marker_color="#f0a45d",
            marker_line_color="#ffd28b",
            marker_line_width=1,
            width=0.65,
            customdata=[[
                region["Start"],
                region["End"],
                region["Length"],
                region["GC%"],
                region["Annotation"]
            ]],
            hovertemplate=(
                "<b>%{y}</b><br>"
                "Start: %{customdata[0]} bp<br>"
                "End: %{customdata[1]} bp<br>"
                "Length: %{customdata[2]} bp<br>"
                "GC Content: %{customdata[3]}%<br>"
                "Annotation: %{customdata[4]}"
                "<extra></extra>"
            ),
            showlegend=False
        ))

    fig.update_layout(
        template="plotly_dark",
        paper_bgcolor="#0b1120",
        plot_bgcolor="#0b1120",
        height=750,
        barmode="overlay",
        bargap=0.25,
        title="Dengue Virus 1 — Genome Annotation & Candidate Regions",
        xaxis=dict(
            title="Genome Position (bp)",
            range=[0, 10736],
            tickformat=",",
            gridcolor="#263a56",
            zeroline=False
        ),
        yaxis=dict(
            title="Genome Features / Candidate Regions",
            autorange="reversed",
            gridcolor="#17253a"
        ),
        margin=dict(l=120, r=35, t=75, b=60)
    )

    st.plotly_chart(fig, use_container_width=True)

    st.markdown("### Candidate Region Coordinates")

    st.dataframe(
        candidate_df[
            ["Region", "Start", "End", "Length", "GC%", "Annotation"]
        ],
        use_container_width=True,
        hide_index=True
    )

    st.markdown("### Genome Annotation Overview")

    st.dataframe(
        feature_df,
        use_container_width=True,
        hide_index=True
    )

    st.caption(
        "Genome features are based on the reference genome annotation. "
        "Candidate regions R1–R7 are highlighted separately. "
        "Overlapping annotations such as prM and M are retained."
    )


# =========================================================
# CANDIDATE EXPLORER
# =========================================================
elif page == "Candidate Explorer":

    st.markdown("## Candidate Explorer")
    st.write(
        "Explore individual Dengue candidate regions, their sequence "
        "properties, nucleotide composition, and genomic locations."
    )

    candidate_info = {
        "R1": (1, 954, "5′ UTR, Capsid, prM/M, Envelope"),
        "R2": (1064, 3008, "Envelope, NS1"),
        "R3": (3128, 3278, "NS1"),
        "R4": (3483, 5094, "NS2A, NS2B, NS3"),
        "R5": (5917, 6109, "NS3"),
        "R6": (6221, 8910, "NS3, NS4A, 2K, NS4B, NS5"),
        "R7": (10127, 10736, "NS5, 3′ UTR")
    }

    region_names = [f"R{i+1}" for i in range(len(candidate_records))]

    selected_region = st.selectbox(
        "Select Candidate Region",
        region_names
    )

    selected_index = region_names.index(selected_region)
    selected_record = candidate_records[selected_index]
    selected_sequence = str(selected_record.seq).upper()

    start, end, annotation = candidate_info[selected_region]
    sequence_length = len(selected_sequence)

    gc_count = selected_sequence.count("G") + selected_sequence.count("C")
    gc_percentage = (gc_count / sequence_length) * 100 if sequence_length else 0

    a_count = selected_sequence.count("A")
    t_count = selected_sequence.count("T")
    g_count = selected_sequence.count("G")
    c_count = selected_sequence.count("C")
    n_count = selected_sequence.count("N")

    st.markdown("---")
    st.markdown(f"### Selected Region: {selected_region}")

    c1, c2, c3, c4 = st.columns(4)

    c1.metric("Sequence Length", f"{sequence_length:,} bp")
    c2.metric("GC Content", f"{gc_percentage:.2f}%")
    c3.metric("Start Position", f"{start:,}")
    c4.metric("End Position", f"{end:,}")

    st.markdown("### Genomic Information")

    st.write(f"**Candidate:** {selected_region}")
    st.write(f"**Genome Annotation:** {annotation}")
    st.write(f"**Reference:** Dengue Virus 1 — Hawaii")
    st.write(f"**Sequence ID:** {selected_record.id}")

    st.markdown("### Nucleotide Composition")

    nucleotide_df = pd.DataFrame({
        "Nucleotide": ["A", "T", "G", "C", "N"],
        "Count": [a_count, t_count, g_count, c_count, n_count]
    })

    fig_comp = px.bar(
        nucleotide_df,
        x="Nucleotide",
        y="Count",
        color="Nucleotide",
        text="Count",
        color_discrete_sequence=[
            "#45D6C5", "#80C9F8", "#F4A261",
            "#F7A8B8", "#B39DDB"
        ]
    )

    fig_comp.update_layout(
        template="plotly_dark",
        paper_bgcolor="#0b1120",
        plot_bgcolor="#0b1120",
        height=380,
        showlegend=False,
        xaxis=dict(
            tickfont=dict(color="white", size=14),
            title_font=dict(color="white")
        ),
        yaxis=dict(
            tickfont=dict(color="white"),
            title="Nucleotide Count",
            title_font=dict(color="white")
        )
    )

    fig_comp.update_traces(
        textposition="outside",
        textfont=dict(color="white")
    )

    st.plotly_chart(fig_comp, use_container_width=True)

    st.markdown("### Nucleotide Counts")

    st.dataframe(
        nucleotide_df,
        use_container_width=True,
        hide_index=True
    )

    st.markdown("### Candidate Nucleotide Sequence")

    wrapped_sequence = "\n".join(
        selected_sequence[i:i+60]
        for i in range(0, len(selected_sequence), 60)
    )

    st.text_area(
    "Sequence (5′ → 3′)",
    value=wrapped_sequence,
    height=250,
    key="candidate_sequence_box"
)

    st.markdown(
    """
    <style>
    div[data-testid="stTextArea"] textarea {
        color: black !important;
        -webkit-text-fill-color: black !important;
        background-color: white !important;
    }
    </style>
    """,
    unsafe_allow_html=True
)

    st.caption(
        "Sequence properties are calculated from the loaded candidate FASTA. "
        "Candidate regions are computationally identified regions and are "
        "not experimentally validated diagnostic targets."
    )
    
        # Genomic location
    st.markdown("### 📍 Genomic Location")

    location_df = pd.DataFrame({
        "Parameter": ["Start Position", "End Position", "Region Length"],
        "Value": [
            f"{start:,} bp",
            f"{end:,} bp",
            f"{sequence_length:,} bp"
        ]
    })

    st.dataframe(
        location_df,
        use_container_width=True,
        hide_index=True
    )

    
    # Genome Annotation
    st.markdown("### 🧬 Genome Annotation")
    st.info(f"**{selected_region}** overlaps: {annotation}")

    # Sequence properties
    st.markdown("### Sequence Properties")

    prop1, prop2 = st.columns(2)

    with prop1:
        st.markdown("#### GC Content")

        gc_fig = go.Figure(go.Indicator(
            mode="gauge+number",
            value=gc_percentage,
            number={
                "suffix": "%",
                "font": {"color": "#45D6C5"}
            },
            gauge={
                "axis": {"range": [0, 100]},
                "bar": {"color": "#45D6C5"},
                "bgcolor": "#142238",
                "bordercolor": "#263A56",
                "steps": [
                    {"range": [0, 40], "color": "#20334b"},
                    {"range": [40, 60], "color": "#183f4b"},
                    {"range": [60, 100], "color": "#20334b"}
                ]
            }
        ))

        gc_fig.update_layout(
            template="plotly_dark",
            paper_bgcolor="#0b1120",
            height=260,
            margin=dict(l=25, r=25, t=30, b=20)
        )

        st.plotly_chart(gc_fig, use_container_width=True)

    with prop2:

        st.markdown("#### Sequence Quality Summary")

        st.metric("Ambiguous N Bases", n_count)

        if n_count == 0:
            st.success("No ambiguous N bases recorded for this region.")
        else:
            st.warning(
                f"{n_count} ambiguous N bases are present in this region."
            )

        st.caption(
            "GC content represents the percentage of guanine and cytosine "
            "bases in the candidate sequence."
        )

    # =========================================================
    # COMPARATIVE ALIGNMENT ANALYSIS
    # =========================================================

    st.markdown("---")
    st.markdown("## 🔬 Comparative Alignment Analysis")

    # Get data for the currently selected region
    selected_comparison = master_df[
        master_df["Region"] == selected_region
    ].iloc[0]

    z_col, h_col = st.columns(2)

    with z_col:
        st.markdown("### Dengue vs Zika")

        st.metric(
            "Longest Local Alignment",
            f'{selected_comparison["Zika_longest_alignment_bp"]} bp'
        )

        st.metric(
            "Sequence Identity",
            f'{selected_comparison["Zika_identity_percent"]:.2f}%'
        )

        st.metric(
            "E-value",
            f'{selected_comparison["Zika_Evalue"]}'
        )

        st.metric(
            "Bit Score",
            f'{selected_comparison["Zika_bit_score"]}'
        )

    with h_col:
        st.markdown("### Dengue vs Human")

        st.metric(
            "Longest Local Alignment",
            f'{selected_comparison["Human_longest_alignment_bp"]} bp'
        )

        st.metric(
            "Sequence Identity",
            f'{selected_comparison["Human_identity_percent"]:.2f}%'
        )

        st.metric(
            "E-value",
            f'{selected_comparison["Human_Evalue"]}'
        )

        st.metric(
            "Bit Score",
            f'{selected_comparison["Human_bit_score"]}'
        )

    # Alignment length chart for all candidates
    st.markdown("### Alignment Length Comparison")

    length_df = master_df[[
        "Region",
        "Zika_longest_alignment_bp",
        "Human_longest_alignment_bp"
    ]].copy()

    length_df = length_df.rename(columns={
        "Zika_longest_alignment_bp": "Dengue vs Zika",
        "Human_longest_alignment_bp": "Dengue vs Human"
    })

    length_df = length_df.melt(
        id_vars="Region",
        var_name="Comparison",
        value_name="Alignment Length (bp)"
    )

    fig_length = px.bar(
        length_df,
        x="Region",
        y="Alignment Length (bp)",
        color="Comparison",
        barmode="group",
        title="Local Alignment Length Across Candidate Regions"
    )

    fig_length.update_layout(
        template="plotly_dark",
        paper_bgcolor="#0b1120",
        plot_bgcolor="#0b1120",
        font_color="white",
        height=400
    )

    st.plotly_chart(fig_length, use_container_width=True)

    # Sequence identity chart for all candidates
    st.markdown("### Sequence Identity Comparison")

    identity_df = master_df[[
        "Region",
        "Zika_identity_percent",
        "Human_identity_percent"
    ]].copy()

    identity_df = identity_df.rename(columns={
        "Zika_identity_percent": "Dengue vs Zika",
        "Human_identity_percent": "Dengue vs Human"
    })

    identity_df = identity_df.melt(
        id_vars="Region",
        var_name="Comparison",
        value_name="Sequence Identity (%)"
    )

    fig_identity = px.bar(
        identity_df,
        x="Region",
        y="Sequence Identity (%)",
        color="Comparison",
        barmode="group",
        title="Sequence Identity Across Candidate Regions"
    )

    fig_identity.update_layout(
        template="plotly_dark",
        paper_bgcolor="#0b1120",
        plot_bgcolor="#0b1120",
        font_color="white",
        height=400
    )

    st.plotly_chart(fig_identity, use_container_width=True)

    # Candidate region comparison table
    st.markdown("### Candidate Region Context")

    context_df = master_df[[
        "Region",
        "Length_bp",
        "GC_percent",
        "Zika_longest_alignment_bp",
        "Zika_identity_percent",
        "Human_longest_alignment_bp",
        "Human_identity_percent"
    ]].copy()

    st.dataframe(
        context_df,
        use_container_width=True,
        hide_index=True
    )

    st.warning(
        "These results represent computational local sequence alignments. "
        "Short alignments and sequence similarity alone do not establish "
        "diagnostic specificity or clinical validity."
    )
    # Comparative results
    st.markdown("---")
    # Temporary CSV diagnostic
    
    # Alignment length chart


    
    

# =========================================================
# RESULTS TABLE
# =========================================================
elif page == "Results Table":

    st.markdown("## 📊 Results Table")
    st.write(
        "Complete overview of the seven candidate genomic regions "
        "and their comparative alignment results."
    )

    # Complete candidate comparison table
    results_df = master_df.copy()

    st.markdown("### Candidate Region Summary")

    st.dataframe(
        results_df,
        use_container_width=True,
        hide_index=True
    )

    # Filter by candidate
    st.markdown("### Filter Candidate Regions")

    selected_candidates = st.multiselect(
        "Select regions to display",
        options=results_df["Region"].tolist(),
        default=results_df["Region"].tolist()
    )

    filtered_df = results_df[
        results_df["Region"].isin(selected_candidates)
    ]

    st.dataframe(
        filtered_df,
        use_container_width=True,
        hide_index=True
    )

       # Download filtered data
    csv_data = filtered_df.to_csv(index=False).encode("utf-8")

    st.download_button(
        label="📥 Download Filtered Results as CSV",
        data=csv_data,
        file_name="dengue_filtered_candidate_results.csv",
        mime="text/csv"
    )
    # Comparison charts
    st.markdown("---")
    st.markdown("## 📈 Interactive Candidate Comparison")

    chart_col1, chart_col2 = st.columns(2)

    with chart_col1:
        chart_type = st.selectbox(
            "Select comparison",
            [
                "Candidate Region Length",
                "Dengue–Zika Alignment Length",
                "Dengue–Human Alignment Length",
                "Dengue–Zika Identity",
                "Dengue–Human Identity",
                "GC Content"
            ]
        )

    metric_mapping = {
        "Candidate Region Length": ("Length_bp", "Length (bp)"),
        "Dengue–Zika Alignment Length": ("Zika_longest_alignment_bp", "Alignment Length (bp)"),
        "Dengue–Human Alignment Length": ("Human_longest_alignment_bp", "Alignment Length (bp)"),
        "Dengue–Zika Identity": ("Zika_identity_percent", "Identity (%)"),
        "Dengue–Human Identity": ("Human_identity_percent", "Identity (%)"),
        "GC Content": ("GC_percent", "GC Content (%)")
    }

    selected_metric, axis_label = metric_mapping[chart_type]

    if not filtered_df.empty:

        comparison_fig = px.bar(
            filtered_df,
            x="Region",
            y=selected_metric,
            color="Region",
            text=selected_metric,
            title=f"{chart_type} Comparison",
            labels={
                "Region": "Candidate Region",
                selected_metric: axis_label
            }
        )

        comparison_fig.update_traces(textposition="outside")

            comparison_fig.update_traces(textposition="outside")

        else:

            comparison_fig = px.line(
                filtered_df,
                x="Region",
                y=selected_metric,
                markers=True,
                labels={
                    "Region": "Candidate Region",
                    selected_metric: axis_label
                }
            )

        comparison_fig.update_layout(
            template="plotly_dark",
            paper_bgcolor="#0b1120",
            plot_bgcolor="#0b1120",
            height=450,
            xaxis_title="Candidate Region",
            yaxis_title=axis_label
        )

        st.plotly_chart(
            comparison_fig,
            use_container_width=True
        )

    else:
        st.warning("No candidate regions match your current search/filter.")

    # Summary
    st.markdown("---")
    st.markdown("## 📌 Comparison Summary")

    if not filtered_df.empty:

        summary_col1, summary_col2, summary_col3 = st.columns(3)

        summary_col1.metric(
            "Regions Displayed",
            len(filtered_df)
        )

        summary_col2.metric(
            "Average Candidate Length",
            f'{filtered_df["Length_bp"].mean():,.1f} bp'
        )

        summary_col3.metric(
            "Average GC Content",
            f'{filtered_df["GC_percent"].mean():.2f}%'
        )

    st.caption(
        "Alignment measurements represent exploratory local BLAST comparisons. "
        "They do not independently establish diagnostic specificity or clinical performance."
    )
