"""Create the editable course report from an auditable manuscript and saved figures.

Run with the Codex bundled Python. This script does not train, download, or edit
the frozen scientific outputs. Use the document skill renderer after building.
"""
from pathlib import Path
import hashlib
import json
import re
import html
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'outputs' / 'paper'
OUT.mkdir(parents=True, exist_ok=True)
FIGS = ROOT / '.codex-paper-build/figures'
SOURCE = ROOT / 'paper_manuscript.md'
metadata = json.loads((ROOT/'paper_materials/reference_metadata.json').read_text(encoding='utf-8'))
records = {r['doi']:r for r in metadata['records']}

DOIS = [
 '10.1093/nar/gkad1004','10.1038/s42256-022-00580-7',
 '10.1016/j.jep.2019.111900','10.1016/j.phymed.2021.153813',
 '10.3389/fchem.2026.1912431','10.1016/j.phrs.2010.02.007',
 '10.1016/j.ejmech.2015.04.044','10.1016/S0006-2952(01)00597-4',
 '10.15806/j.issn.2311-8571.2016.0050','10.1002/bmc.4032',
 '10.1111/j.1600-0773.1997.tb00010.x','10.1002/cpt.3454',
 '10.1038/s41598-017-02747-4','10.1016/j.heliyon.2023.e18569',
 None,'10.3390/molecules28237725','10.19540/j.cnki.cjcmm.20170523.002',
 '10.1021/acs.jcim.1c00203','10.1186/s13321-021-00522-2',
 '10.1016/j.bmcl.2010.07.054',
]
FALLBACKS = {
 9: 'Hu DD, et al. (2017). Evaluation of the pharmacokinetics and renal excretion of Ma-Zi-Ren-Wan in health subjects. World Journal of Traditional Chinese Medicine, 3(2), 8–15.',
 12: 'Blöcher JA, et al. (2025). Sex-Dependent Effects of CYP2D6 on the Pharmacokinetics of Berberine in Humans. Clinical Pharmacology & Therapeutics, 117(1), 250–260.',
 14: 'Zhou H, Li T, Li B, Sun S. (2023). Skin health properties of Paeonia lactiflora flower extracts and tyrosinase inhibitors and free radical scavengers identified by HPLC post-column bioactivity assays. Heliyon, 9, e18569.',
 15: 'US Food and Drug Administration. (2024). CELEBREX prescribing information. Section 12.3 and Table 4. https://www.accessdata.fda.gov/drugsatfda_docs/label/2024/020998s058lbl.pdf',
 16: 'Li J, Zhang Q, Chen Y, Lu C, Tong Y. (2023). Pharmacokinetics, Tissue Distribution and Excretion of Demethyleneberberine, a Metabolite of Berberine, in Rats and Mice. Molecules, 28(23), 7725.',
 17: 'Zheng JY, et al. (2017). Pharmacokinetics and oral bioavailability of palmatine and jatrorrhizine in Huangteng in rats. Zhongguo Zhong Yao Za Zhi, 42(14), 2773–2778. PMID 29098836.',
}

def citation(i, doi):
    if i == 8:
        text = 'Chi YS, et al. (2001). Effect of wogonin, a plant flavone from Scutellaria radix, on the suppression of cyclooxygenase-2 and the induction of inducible nitric oxide synthase in lipopolysaccharide-treated RAW 264.7 cells. Biochemical Pharmacology, 61, 1195–1203.'
    elif i in FALLBACKS:
        text = FALLBACKS[i]
    else:
        m = records[doi]
        assert 'title' in m, (doi, m)
        authors = m['author']
        a = authors[0]
        initials = ''.join(x[0] for x in re.split(r'[\s-]+', a.get('given','')) if x)
        author = a['family'] + ' ' + initials + (', et al.' if len(authors)>1 else '.')
        year = m.get('published',m.get('issued'))['date-parts'][0][0]
        journal = m.get('container-title',[''])[0]
        volume = m.get('volume','')
        page = m.get('page', m.get('article-number',''))
        if i==1: year=2024
        text = f"{author} ({year}). {m['title'][0]}. {journal}"
        if volume: text += ', ' + volume
        if page: text += ', ' + page
        text += '.'
    if doi: text += ' https://doi.org/' + doi
    return f'[{i}] ' + html.unescape(text)

doc = Document()
sec = doc.sections[0]
sec.page_width = Inches(8.5); sec.page_height=Inches(11)
sec.top_margin=Inches(.72); sec.bottom_margin=Inches(.7)
sec.left_margin=sec.right_margin=Inches(.8)
sec.header_distance=Inches(.25);sec.footer_distance=Inches(.3)
for name in ['Normal','Title','Subtitle','Heading 1','Heading 2','Caption']:
    style=doc.styles[name]
    style.font.name='Times New Roman';style.font.color.rgb=RGBColor(0,0,0)
    style.element.rPr.rFonts.set(qn('w:eastAsia'),'Times New Roman')
    for attr in ['asciiTheme','eastAsiaTheme','hAnsiTheme','cstheme']:
        style.element.rPr.rFonts.attrib.pop(qn('w:'+attr),None)
    if style.element.rPr is not None:
        for color in style.element.rPr.findall(qn('w:color')):
            for attr in ['themeColor','themeTint','themeShade']:
                color.attrib.pop(qn('w:'+attr),None)
normal=doc.styles['Normal'];normal.font.size=Pt(11.5)
normal.paragraph_format.line_spacing=1.08
normal.paragraph_format.space_after=Pt(7)
normal.paragraph_format.widow_control=True
for name,size in [('Heading 1',15),('Heading 2',12.5)]:
    s=doc.styles[name];s.font.size=Pt(size);s.font.bold=True
    s.paragraph_format.space_before=Pt(8);s.paragraph_format.space_after=Pt(7)
    s.paragraph_format.keep_with_next=True
doc.styles['Title'].font.size=Pt(20)
doc.styles['Title'].font.bold=True
doc.styles['Title'].paragraph_format.space_after=Pt(8)
doc.styles['Title'].paragraph_format.line_spacing=1.02
doc.styles['Caption'].font.size=Pt(9.5)
doc.styles['Caption'].font.italic=False
doc.styles['Caption'].font.bold=False
doc.styles['Caption'].paragraph_format.line_spacing=1.02
doc.styles['Caption'].paragraph_format.space_after=Pt(9)
# The built-in template carries a decorative title border. Remove style borders.
for style in doc.styles:
    for border in list(style.element.iter(qn('w:pBdr'))):
        border.getparent().remove(border)

header=sec.header.paragraphs[0]
header.text='QBIO 460     |     Kevin Li and Andy Wu'
header.runs[0].font.size=Pt(8.5)
footer=sec.footer.paragraphs[0];footer.alignment=WD_ALIGN_PARAGRAPH.RIGHT
run=footer.add_run();run.font.size=Pt(9)
fld=OxmlElement('w:fldSimple');fld.set(qn('w:instr'),'PAGE');run._r.addnext(fld)
doc.core_properties.title='Machine Learning, Molecular Docking, and Source-Verified Experimental Evidence for COX-2 Inhibition by TCM-Associated Constituents: A Controlled Negative Result Across 111 Representation-Model Pairings'
doc.core_properties.author='Kevin Li and Andy Wu'
doc.core_properties.subject='QBIO 460 final project report'
doc.core_properties.keywords='COX-2, TCM, MoLFormer, molecular representation, experimental evidence'

def add_inline(par, text):
    # Italicize scientific binomials without embedding markup in the manuscript.
    species=r'(Scutellaria baicalensis|Coptis chinensis|Glycyrrhiza uralensis|Paeonia lactiflora|Salvia miltiorrhiza)'
    for part in re.split(species,text):
        if not part: continue
        r=par.add_run(part)
        if re.fullmatch(species,part):r.italic=True

def table(lines):
    vals=[[v.strip() for v in line.strip().strip('|').split('|')] for line in lines]
    vals=[vals[0]]+vals[2:]
    t=doc.add_table(rows=len(vals),cols=len(vals[0]));t.alignment=WD_TABLE_ALIGNMENT.CENTER
    t.autofit=False
    widths=[3.55,.8,1.25,1.3] if len(vals[0])==4 else ([2.1,4.8] if len(vals[0])==2 else [6.9/len(vals[0])]*len(vals[0]))
    for col,w in zip(t.columns,widths):col.width=Inches(w)
    for r,row in enumerate(vals):
        for c,text in enumerate(row):
            cell=t.cell(r,c);cell.width=Inches(widths[c]);cell.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
            p=cell.paragraphs[0];p.paragraph_format.space_after=Pt(4);p.paragraph_format.space_before=Pt(4);p.paragraph_format.line_spacing=1.02
            p.alignment=WD_ALIGN_PARAGRAPH.LEFT if (c==0 or len(vals[0])==2) else WD_ALIGN_PARAGRAPH.CENTER
            run=p.add_run(text);run.font.size=Pt(9.5);run.bold=(r==0)
            pr=cell._tc.get_or_add_tcPr()
            borders=OxmlElement('w:tcBorders')
            for edge in ['top','left','bottom','right']:
                el=OxmlElement('w:'+edge);el.set(qn('w:val'),'single');el.set(qn('w:sz'),'4');el.set(qn('w:color'),'D9D9D9');borders.append(el)
            pr.append(borders)
            margins=OxmlElement('w:tcMar')
            for edge,v in [('top',70),('bottom',70),('left',90),('right',90)]:
                el=OxmlElement('w:'+edge);el.set(qn('w:w'),str(v));el.set(qn('w:type'),'dxa');margins.append(el)
            pr.append(margins)
            shade=OxmlElement('w:shd');shade.set(qn('w:fill'),'DCE5ED' if r==0 else ('F6F7F8' if r%2==0 else 'FFFFFF'));pr.append(shade)
        trpr=t.rows[r]._tr.get_or_add_trPr();cant=OxmlElement('w:cantSplit');trpr.append(cant)
        if r==0:
            repeat=OxmlElement('w:tblHeader');trpr.append(repeat)
    doc.add_paragraph().paragraph_format.space_after=Pt(1)

text=SOURCE.read_text(encoding='utf-8')
lines=text.splitlines();i=0;figures=[]
while i<len(lines):
    line=lines[i].strip();i+=1
    if not line:continue
    if line==':::page':doc.add_page_break();continue
    if line==':::references':
        for n,doi in enumerate(DOIS,1):
            if n==10:
                doc.add_page_break()
                doc.add_heading('References continued',level=1)
            p=doc.add_paragraph(citation(n,doi));p.paragraph_format.line_spacing=1.02;p.paragraph_format.space_after=Pt(9)
            p.paragraph_format.left_indent=Inches(.25);p.paragraph_format.first_line_indent=Inches(-.25)
            for r in p.runs:r.font.size=Pt(11)
        continue
    if line.startswith('# '):doc.add_paragraph(line[2:],style='Title');continue
    if line.startswith('### '):doc.add_heading(line[4:],level=2);continue
    if line.startswith('## '):doc.add_heading(line[3:],level=1);continue
    if line.startswith('!['):
        name=re.search(r'\]\(([^)]+)\)',line).group(1);path=FIGS/name;assert path.exists()
        p=doc.add_paragraph();p.alignment=WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.keep_with_next=True;p.paragraph_format.space_after=Pt(4)
        pic=p.add_run().add_picture(str(path),width=Inches(6.9))
        pic._inline.docPr.set('descr',line[2:line.index(']')])
        figures.append({'file':str(path),'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
        continue
    if line.startswith('|'):
        rows=[line]
        while i<len(lines) and lines[i].strip().startswith('|'):rows.append(lines[i].strip());i+=1
        table(rows);continue
    if line.startswith('Figure '):p=doc.add_paragraph(style='Caption')
    elif line.startswith('Table '):
        p=doc.add_paragraph(style='Caption');p.paragraph_format.keep_with_next=True
    else:p=doc.add_paragraph()
    add_inline(p,line)

dest=OUT/'QBIO460_TCM_COX2_Final_Report.docx'
doc.save(dest)
manifest={'manuscript':str(SOURCE),'manuscript_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),'docx':str(dest),'docx_sha256':hashlib.sha256(dest.read_bytes()).hexdigest(),'figures':figures,'reference_count':len(DOIS),'word_count_approx':len(text.split()),'bonus':'Appendix B, binding-affinity pilot (validation-only; confirmation split sealed)','data_changed':False}
(OUT/'paper_build_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
print(json.dumps({'docx':str(dest),'figures':len(figures),'references':len(DOIS),'words':manifest['word_count_approx']},indent=2))
