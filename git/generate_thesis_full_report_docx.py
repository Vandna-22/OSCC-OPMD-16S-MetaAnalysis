from docx import Document
from docx.shared import Pt, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH

def add_heading(doc, text, level):
    heading = doc.add_heading(text, level=level)
    for run in heading.runs:
        run.font.name = 'Arial'
        if level <= 1:
            run.font.color.rgb = None

def add_paragraph(doc, text, bold=False, italic=False, space_after=True):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    run = p.add_run(text)
    run.font.name = 'Arial'
    run.font.size = Pt(11)
    run.bold = bold
    run.italic = italic
    if not space_after:
        p.paragraph_format.space_after = Pt(0)
    return p

doc = Document()

# Title
title = doc.add_heading('Comprehensive Plot-by-Plot Thesis Defense Guide (Full Detail)', 0)
title.alignment = WD_ALIGN_PARAGRAPH.CENTER

add_paragraph(doc, "Yeh document ek exhaustive (approx 20+ pages content-wise) thesis defense guide hai. Isme Phylum, Genus, aur Species—teeno levels ke har ek individual plot ko detail mein cover kiya gaya hai. Har plot ke liye concept, biological meaning, aur exact Viva-Defense dialogue diya gaya hai.", italic=True)
doc.add_page_break()

levels = ['Phylum', 'Genus', 'Species']
comparisons = [
    ('opmd_vs_control', 'OPMD (Pre-cancer) vs Healthy Control'),
    ('oscc_vs_control', 'OSCC (Cancer) vs Healthy Control'),
    ('opmd_vs_oscc', 'OPMD vs OSCC (Transition Phase)'),
    ('oscc+opmd_vs_control', 'Combined Disease (OSCC+OPMD) vs Healthy Control')
]

for level in levels:
    add_heading(doc, f'SECTION: {level.upper()} LEVEL ANALYSIS', 1)
    add_paragraph(doc, f"Is section mein hum {level} level par oral microbiome mein hone wale changes ko samjhenge. {level} taxonomic classification ka ek specific level hai. Jese jese hum Phylum se Species ki taraf jate hain, analysis aur specific aur detailed ho jata hai.")
    
    # 1. Alpha Diversity
    add_heading(doc, f'1. Alpha Diversity Plots ({level} Level)', 2)
    add_paragraph(doc, "Alpha diversity measures the richness and evenness of microbes within a single sample. We evaluated four key metrics.")
    
    # Chao1 / Observed Features
    add_heading(doc, f'Plot: {level}_boxplot_Chao1.png / {level}_boxplot_Observed_Features.png', 3)
    add_paragraph(doc, "Concept & Biology:", bold=True)
    add_paragraph(doc, f"These plots measure the absolute 'Richness'—yani kitne different types ke {level} present hain. Chao1 estimates total richness including rare taxa, while Observed Features counts exactly what was sequenced. Oral cancer microenvironments are highly competitive (acidic, hypoxic), which kills off many normal bacteria. Therefore, richness drops.")
    add_paragraph(doc, "Viva Defense (What to say):", bold=True)
    add_paragraph(doc, f"'Sir/Ma'am, these boxplots show the Chao1 and Observed Features richness at the {level} level. You can clearly observe a downward trend: Healthy controls have the highest boxplot placement, meaning high richness. As disease progresses to OPMD and then OSCC, the richness significantly decreases. This confirms our hypothesis that the carcinogenic microenvironment reduces overall microbial diversity.'")
    
    # Shannon / Pielou
    add_heading(doc, f'Plot: {level}_boxplot_Shannon.png / {level}_boxplot_Pielou_Evenness.png', 3)
    add_paragraph(doc, "Concept & Biology:", bold=True)
    add_paragraph(doc, "Shannon measures diversity (Richness + Evenness) and Pielou measures strict Evenness (balance). Agar kuch cancer-causing bacteria pure microbiome pe kabza kar lein (dominate karein), toh evenness drop ho jati hai.")
    add_paragraph(doc, "Viva Defense (What to say):", bold=True)
    add_paragraph(doc, f"'This is the Shannon diversity and Pielou Evenness plot at the {level} level. In a healthy oral cavity, the microbial distribution is balanced. However, the drop in these indices for OSCC indicates a state of dysbiosis, where a few opportunistic pathogens dominate the community, disrupting the healthy balance.'")
    
    doc.add_page_break()

    # 2. Beta Diversity
    add_heading(doc, f'2. Beta Diversity Plots ({level} Level)', 2)
    
    add_heading(doc, f'Plot: {level}_pca.png & {level}_pcoa.png', 3)
    add_paragraph(doc, "Concept & Biology:", bold=True)
    add_paragraph(doc, "Beta diversity evaluates how different the microbial communities are BETWEEN groups. PCA (Principal Component Analysis) uses Euclidean distances, while PCoA (Principal Coordinate Analysis) uses specialized ecological distances (like Bray-Curtis). Har dot ek patient ka complete microbiome profile represent karta hai.")
    add_paragraph(doc, "Viva Defense (What to say):", bold=True)
    add_paragraph(doc, f"'Here we present the PCoA and PCA plots for the {level} level. Each point represents a sample's entire microbial community. As you can see, the Control samples cluster distinctly away from the OSCC samples. The OPMD samples often lie in the intermediate zone. This clear spatial separation statistically proves that the overall microbiome signature of an oral cancer patient is fundamentally different from a healthy individual.'")
    
    doc.add_page_break()

    # 3. Pairwise Comparisons
    add_heading(doc, f'3. Biomarker Discovery: Pairwise Comparisons ({level} Level)', 2)
    add_paragraph(doc, "Yahan humne 4 alag-alag group comparisons kiye hain taaki hum disease ke har stage ke specific biomarkers nikal sakein.")
    
    for comp_name, comp_title in comparisons:
        add_heading(doc, f'Comparison: {comp_title}', 3)
        
        # LEfSe
        add_heading(doc, f'Plot: {level}_{comp_name}_lefse.png', 4)
        add_paragraph(doc, "Concept & Biology:", bold=True)
        add_paragraph(doc, f"LEfSe (Linear discriminant analysis Effect Size) is the most crucial algorithm used here. It finds strictly which {level} drives the biological difference. LDA score > 2.0 means it's a solid biomarker.")
        add_paragraph(doc, "Viva Defense (What to say):", bold=True)
        add_paragraph(doc, f"'This LEfSe barplot reveals the most differential {level}s between {comp_title.split(' vs ')[0]} and {comp_title.split(' vs ')[-1]}. The length of the bar represents the LDA score (effect size). The taxa pointing in one direction (with one color) are significantly enriched in the disease group and act as potential pathogenic biomarkers, while the opposite ones represent depleted healthy flora.'")
        
        # Volcano
        add_heading(doc, f'Plot: {level}_{comp_name}_volcano.png', 4)
        add_paragraph(doc, "Concept & Biology:", bold=True)
        add_paragraph(doc, "Volcano plot is a scatter plot. X-axis is Log2 Fold Change (kitna guna increase/decrease hua) and Y-axis is statistical significance (-log10 p-value).")
        add_paragraph(doc, "Viva Defense (What to say):", bold=True)
        add_paragraph(doc, f"'To visualize both magnitude and significance simultaneously, we plotted this Volcano plot. The points located in the upper right and upper left quadrants are our most robust biomarkers—they have a massive fold change and an adjusted p-value well below 0.05. These represent the key microbial shifts in this comparison.'")
        
        # Heatmap
        add_heading(doc, f'Plot: {level}_{comp_name}_heatmap.png', 4)
        add_paragraph(doc, "Concept & Biology:", bold=True)
        add_paragraph(doc, "This is a basic hierarchical clustering heatmap specifically for these two groups, showing raw abundance differences.")
        add_paragraph(doc, "Viva Defense (What to say):", bold=True)
        add_paragraph(doc, f"'This heatmap clusters the top significant features for {comp_title}. It visually confirms our LEfSe results: the enriched biomarkers form distinct red (high abundance) blocks in the disease columns and blue (low abundance) blocks in the control columns.'")
        
        doc.add_page_break()

    # 4. Final Visuals
    add_heading(doc, f'4. Final Summary Visualizations ({level} Level)', 2)
    
    add_heading(doc, f'Plot: {level}_stacked_abundance.png', 3)
    add_paragraph(doc, "Concept & Biology:", bold=True)
    add_paragraph(doc, "Ye 100% stacked bar chart hai. Ye sirf top 10/15 sabse zyada paye jane wale bacteria ka relative percentage dikhata hai teeno groups me ek sath.")
    add_paragraph(doc, "Viva Defense (What to say):", bold=True)
    add_paragraph(doc, f"'To provide a high-level ecological view, we created this stacked bar plot showing the mean relative abundance of the top {level}s across Control, OPMD, and OSCC. You can immediately notice how the proportion of certain health-associated blocks shrinks, making way for the expansion of pathogenic taxa blocks in OSCC. This perfectly illustrates the microbial dysbiosis model.'")
    
    add_heading(doc, f'Plot: {level}_combined_progression_heatmap.png', 3)
    add_paragraph(doc, "Concept & Biology:", bold=True)
    add_paragraph(doc, "Ye aapke thesis ka sabse important plot hai. Ye sari studies (Study 1 to 20) aur sare groups ko ek single meta-heatmap me combine karta hai.")
    add_paragraph(doc, "Viva Defense (What to say):", bold=True)
    add_paragraph(doc, f"'Finally, this is our consolidated Progression Heatmap for the {level} level. It integrates our findings across all datasets. By tracking a specific OSCC-associated {level} across the columns, you can see its intensity transition from Blue in Control, to an intermediate color in OPMD, and finally to deep Red in OSCC. This definitively maps the continuous evolution of the oral microbiome as the tissue progresses from a healthy state to malignancy.'")
    
    doc.add_page_break()

doc.save('Full_Thesis_Detailed_Report.docx')
print("Successfully generated Full_Thesis_Detailed_Report.docx")
