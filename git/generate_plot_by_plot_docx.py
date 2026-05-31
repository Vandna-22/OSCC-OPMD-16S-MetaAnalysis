from docx import Document
from docx.shared import Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH

def add_heading(doc, text, level):
    heading = doc.add_heading(text, level=level)
    for run in heading.runs:
        run.font.name = 'Arial'
        if level == 1:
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
title = doc.add_heading('Plot-by-Plot Examiner Defense Guide', 0)
title.alignment = WD_ALIGN_PARAGRAPH.CENTER

add_paragraph(doc, "Ye document directly ek-ek individual plot ko explain karta hai. Agar examiner koi bhi specific plot screen par open karta hai aur puchta hai 'What is this?', toh aap exact yehi jawab de sakti hain.", italic=True)

# 1. Alpha Diversity
add_heading(doc, '1. Plot Name: Species_boxplot_Chao1.png & Species_violinplot_Chao1.png', 1)
add_paragraph(doc, "Ye Plot Kya Batata Hai (Concept):", bold=True)
add_paragraph(doc, "Ye Alpha Diversity (Richness) ka plot hai. Ye batata hai ki ek sample ke andar kitne alag-alag type ke bacteria (Total count of unique species) present hain. Boxplot aur Violin plot dono same data dikhate hain, bas Violin plot shape (density) bhi dikhata hai.")
add_paragraph(doc, "Examiner Ko Kya Bolna Hai (Defense):", bold=True)
add_paragraph(doc, "'Sir/Ma'am, this plot shows the Chao1 richness index. As you can see, the richness of the microbiome drops as we move from Control to OSCC. Control ki box/line sabse upar hai aur OSCC ki niche. This proves that oral cancer creates a harsh environment where many healthy bacteria die, reducing the overall richness.'")

add_heading(doc, '2. Plot Name: Species_boxplot_Shannon.png', 1)
add_paragraph(doc, "Ye Plot Kya Batata Hai (Concept):", bold=True)
add_paragraph(doc, "Ye bhi Alpha Diversity hai, par 'Shannon Index' richness ke sath Evenness (balance) bhi check karta hai. Agar ek bacteria 99% space le raha hai aur baaki 1%, toh Shannon index low aayega.")
add_paragraph(doc, "Examiner Ko Kya Bolna Hai (Defense):", bold=True)
add_paragraph(doc, "'This is the Shannon diversity index. It shows that healthy oral cavities have a highly diverse and balanced microbiome. But in OSCC, this balance is disrupted (the score drops) because certain pathogenic bacteria start dominating the environment (Dysbiosis).'")

# 2. Beta Diversity
add_heading(doc, '3. Plot Name: Species_pca.png & Species_pcoa.png', 1)
add_paragraph(doc, "Ye Plot Kya Batata Hai (Concept):", bold=True)
add_paragraph(doc, "Ye Beta Diversity plots hain. Har ek dot ek patient (sample) ka pura microbiome profile hai. Ye check karte hain ki 'Control' walo ki community 'OSCC' walo se kitni alag hai.")
add_paragraph(doc, "Examiner Ko Kya Bolna Hai (Defense):", bold=True)
add_paragraph(doc, "'These plots map the entire microbiome profile of all samples into a 2D space. The dots for Control samples cluster together in one area, while OSCC samples cluster in another area. This spatial separation proves that the bacterial community in a healthy mouth is completely distinct from the community in an OSCC mouth.'")

# 3. LEfSe & Biomarkers
add_heading(doc, '4. Plot Name: Species_oscc_vs_control_lefse.png', 1)
add_paragraph(doc, "Ye Plot Kya Batata Hai (Concept):", bold=True)
add_paragraph(doc, "Ye LEfSe Barplot hai. Ye plot direct batata hai ki aapke thesis ke 'Biomarkers' kya hain. Jo bacteria significantly ek group mein zyada hain, unka ek lamba bar banta hai.")
add_paragraph(doc, "Examiner Ko Kya Bolna Hai (Defense):", bold=True)
add_paragraph(doc, "'This is the LEfSe biomarker plot based on LDA scores. The bars extending to the right represent species significantly enriched in OSCC (our pathogenic biomarkers). The bars extending to the left are enriched in Controls. The length of the bar is the LDA score; anything > 2.0 is statistically highly significant.'")

# 4. Volcano Plot
add_heading(doc, '5. Plot Name: Species_oscc_vs_control_volcano.png', 1)
add_paragraph(doc, "Ye Plot Kya Batata Hai (Concept):", bold=True)
add_paragraph(doc, "Ye ek scatter plot hai jo fold-change (abundance me kitna bada difference hai) aur p-value (kitna significant hai) ko ek sath dikhata hai.")
add_paragraph(doc, "Examiner Ko Kya Bolna Hai (Defense):", bold=True)
add_paragraph(doc, "'This Volcano plot visualizes statistical significance. The dots high up on the far right and far left are our most robust biomarkers. The higher the dot is on the Y-axis, the smaller its p-value (more significant). The further it is on the X-axis, the larger the abundance difference between Control and OSCC.'")

# 5. Stacked Barplot
add_heading(doc, '6. Plot Name: species_stacked_abundance.png', 1)
add_paragraph(doc, "Ye Plot Kya Batata Hai (Concept):", bold=True)
add_paragraph(doc, "Ye 100% relative abundance barplot hai. Total bacteria agar 100% hai, toh kis bacteria ka kitna percentage hai.")
add_paragraph(doc, "Examiner Ko Kya Bolna Hai (Defense):", bold=True)
add_paragraph(doc, "'This plot displays the relative abundance of the top 15 species. You can visually see the ecological shift here: the colored block representing healthy bacteria (like certain Streptococcus) shrinks significantly in the OSCC bar, while the blocks for pathogenic bacteria expand to take up more percentage.'")

# 6. Final Heatmap
add_heading(doc, '7. Plot Name: species_combined_progression_heatmap.png', 1)
add_paragraph(doc, "Ye Plot Kya Batata Hai (Concept):", bold=True)
add_paragraph(doc, "Ye final Meta-Analysis Heatmap hai. Red ka matlab bacteria present/enriched hai, Blue ka matlab absent/depleted hai. Ye progression (Control -> OPMD -> OSCC) dikhata hai.")
add_paragraph(doc, "Examiner Ko Kya Bolna Hai (Defense):", bold=True)
add_paragraph(doc, "'This is our final combined progression heatmap across multiple studies. It visually proves the disease progression model. As you look across the columns from Control to OPMD to OSCC, you can see OSCC-associated pathogens transitioning from Blue (low abundance in Control) to light red in OPMD, and finally deep Red in OSCC. This shows that the microbiome shift is a gradual, progressive process.'")

doc.save('Plot_By_Plot_Defense_Guide.docx')
print("Successfully generated Plot_By_Plot_Defense_Guide.docx")
