from docx import Document
from docx.shared import Pt, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH

def add_heading(doc, text, level):
    heading = doc.add_heading(text, level=level)
    for run in heading.runs:
        run.font.name = 'Arial'
        run.font.color.rgb = None

def add_paragraph(doc, text, bold=False, italic=False):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    run = p.add_run(text)
    run.font.name = 'Arial'
    run.font.size = Pt(11)
    run.bold = bold
    run.italic = italic
    return p

doc = Document()

# Title
title = doc.add_heading('Comprehensive Microbiome Analysis Report', 0)
title.alignment = WD_ALIGN_PARAGRAPH.CENTER

add_paragraph(doc, "This document provides a basic-to-advanced, step-by-step explanation of every output generated in your microbiome thesis project. It explains 'what', 'why', and 'how' for all the result folders, referencing standard oral microbiome meta-analysis methodologies (e.g., studies from PRJEB39064 / PRJNA databases).", italic=True)

# 1. Background
add_heading(doc, '1. Project Overview & Background (Basic Logic)', 1)
add_paragraph(doc, "Objective: The primary goal of this research is to understand how the oral microbiome changes as a patient transitions from a Healthy state (Control) to a Pre-cancerous state (OPMD - Oral Potentially Malignant Disorders) and finally to Cancer (OSCC - Oral Squamous Cell Carcinoma).")
add_paragraph(doc, "By taking data from public databases (like PRJNA / PRJEB), we performed a meta-analysis. Microbiome data is usually categorized into taxonomic levels: Phylum (broadest), Genus, and Species (most specific).")

# 2. Input Files Results
add_heading(doc, '2. Detailed Explanation of "input files/*_results" Folders', 1)
add_paragraph(doc, "These folders (Phylum_results, Genus_results, Species_results) contain the core statistical analysis. Yahan par humne prove kiya hai ki mathematically aur statistically, konsa bacteria significant hai.")

add_heading(doc, 'A. Alpha Diversity (Boxplots, Violin plots, CSVs)', 2)
add_paragraph(doc, "What is it?: Alpha diversity measures how diverse (rich and even) a single sample is. We calculated metrics like Chao1 (Richness - kitne type ke bacteria hain), Shannon (Richness + Evenness), and Pielou's Evenness (kya sab bacteria equal amount mein hain ya ek hi dominate kar raha hai).")
add_paragraph(doc, "Why & How?: You will see boxplots and violin plots comparing Control, OPMD, and OSCC. Validation: Generally, literature shows that microbiome diversity *decreases* as cancer progresses because cancer creates a harsh environment (acidic/hypoxic) where only specific tumor-associated bacteria survive. Your plots visualize this exact trend.")

add_heading(doc, 'B. Beta Diversity (PCA & PCoA Plots)', 2)
add_paragraph(doc, "What is it?: Beta diversity compares the microbial community composition between different groups. Instead of looking inside one sample, it checks how 'Control' samples differ from 'OSCC' samples globally.")
add_paragraph(doc, "Why & How?: PCA (Principal Component Analysis) and PCoA (Principal Coordinates Analysis) reduce thousands of bacterial variables into 2D points. Validation: In a good result, you should see Control samples clustering on one side and OSCC on the other. OPMD usually lies in the middle, showing the 'disease progression / transition' phase.")

add_heading(doc, 'C. LEfSe Analysis (LEfSe PNGs & CSVs)', 2)
add_paragraph(doc, "What is it?: LEfSe (Linear discriminant analysis Effect Size) is the gold standard algorithm in microbiome research to find 'biomarkers'.")
add_paragraph(doc, "Why & How?: LEfSe uses LDA (Linear Discriminant Analysis) scores. Agar LDA > 2.0 (or 3.0) and p-value < 0.05 hai, means woh bacteria uss specific disease stage (like OSCC) mein significantly high hai. The LEfSe bar plots show these exact bacteria. We did this for all comparisons (e.g., OPMD vs Control, OSCC vs Control).")

add_heading(doc, 'D. Volcano Plots & Heatmaps (Group Comparisons)', 2)
add_paragraph(doc, "What is it?: Volcano plots show statistical significance (p-value on Y-axis) vs magnitude of change (Log2 Fold Change on X-axis). Right side points are enriched in disease, left side points are depleted.")
add_paragraph(doc, "Validation: These are standard publication plots to visually show that we have highly significant biomarkers (dots high up on the graph). The basic heatmaps here show raw abundance differences for these significant taxa.")

# 3. Barplots
add_heading(doc, '3. Detailed Explanation of "output_barplots"', 1)
add_paragraph(doc, "What is it?: The files here (e.g., species_stacked_abundance.png) show the Top 10 or Top 15 most abundant bacteria across Control, OPMD, and OSCC.")
add_paragraph(doc, "How it is calculated: We took the mean relative abundance of all bacteria. For example, total bacteria count in a sample is 100%. Kaunsa bacteria kitna % contribute karta hai. Then we stack them in a single bar for each disease group.")
add_paragraph(doc, "Validation & Interpretation: This is visually the easiest way to show the shift. For example, you might see that 'Streptococcus' takes up 40% of the space in Control, but shrinks to 15% in OSCC, while 'Fusobacterium' or 'Prevotella' (known cancer-associated pathogens) expand in the OSCC bar. The spacing and visual representation makes it extremely easy for examiners to see the ecological shift.")

# 4. Combined Heatmaps
add_heading(doc, '4. Detailed Explanation of "output_combined_heatmaps"', 1)
add_paragraph(doc, "What is it?: These are the final, publication-quality progression heatmaps (Phylum, Genus, Species). They combine all 4 major comparisons (Control vs OPMD, Control vs OSCC, Control vs OSCC+OPMD, OPMD vs OSCC) into one single elegant image.")
add_paragraph(doc, "How it is calculated: We extracted only the LEfSe-validated significant biomarkers (jo biologically important hain). We then calculated their abundance using Z-scores or Log2 Fold Changes across studies.")
add_paragraph(doc, "Validation & Interpretation: Red means High Abundance (Enriched). Blue means Low Abundance (Depleted). \n- When you look at an OSCC-enriched pathogen (e.g., Fusobacterium nucleatum), it will look Blue in Control and Red in OSCC.\n- When you look at a health-associated bacteria (e.g., Rothia), it will look Red in Control and Blue in OSCC.\nThis directly validates the 'progression' theory. Ye heatmaps batate hain ki microbiome achanak se change nahi hota, it gradually changes from Control -> OPMD -> OSCC.")

# Conclusion
add_heading(doc, 'Summary for Thesis Defense', 1)
add_paragraph(doc, "1. Pipeline Flow: Raw Data -> Alpha/Beta Diversity -> LEfSe Biomarker Discovery -> Relative Abundance Barplots -> Final Progression Heatmaps.")
add_paragraph(doc, "2. Validity: Har ek step standard microbiome meta-analysis pipelines ko follow karta hai. We strictly used adjusted p-values and LDA scores to filter out 'noise' and only keep bacteria that actually drive the disease.")
add_paragraph(doc, "3. Story: The overall story you are telling is 'Microbial Dysbiosis'. The healthy balance of oral flora is disrupted in OPMD and completely hijacked by pathogenic/inflammatory bacteria in OSCC.")

doc.save('Thesis_Microbiome_Results_Explanation.docx')
print("Successfully generated Thesis_Microbiome_Results_Explanation.docx")
