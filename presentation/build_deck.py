"""Build the 12-slide (+ thanks) project deck from the Slidesgo template."""
import copy

from pptx import Presentation
from pptx.chart.data import CategoryChartData
from pptx.dml.color import RGBColor
from pptx.enum.chart import XL_CHART_TYPE, XL_LEGEND_POSITION, XL_LABEL_POSITION
from pptx.oxml.ns import qn
from pptx.util import Inches, Pt
from pptx.enum.text import PP_ALIGN

SRC, OUT = "template.pptx", "homology_leakage_presentation.pptx"
BLUE, LIGHT, GREEN, DARK, GREY = "0353A9", "90BCD5", "659E7C", "1B1B1B", "BFBFBF"
# template slide numbers, in presentation order
ORDER = [1, 3, 4, 6, 16, 5, 23, 22, 18, 12, 13, 25, 28, 19, 9]  # 19, 9 are moved to positions 5-6 at the end

prs = Presentation(SRC)


# ---------------------------------------------------------------- structure
def keep_slides(prs, order):
    """Keep only the template slides in `order` (1-based), in that order."""
    sld_ids = prs.slides._sldIdLst
    entries = list(sld_ids)
    keep = [entries[i - 1] for i in order]
    for e in entries:
        sld_ids.remove(e)
        if e not in keep:
            prs.part.drop_rel(e.get(qn("r:id")))
    for e in keep:
        sld_ids.append(e)


keep_slides(prs, ORDER)
S = list(prs.slides)


def shape(slide, sid):
    """Find a shape by its id."""
    for sh in slide.shapes:
        if sh.shape_id == sid:
            return sh
    raise KeyError(sid)


def delete(slide, *sids):
    for sid in sids:
        el = shape(slide, sid)._element
        el.getparent().remove(el)


def set_text(slide, sid, lines, size=None):
    """Replace a shape's text, one paragraph per line, keeping the first run's formatting.
    size: optional font size in pt, to fit longer text than the template's."""
    if isinstance(lines, str):
        lines = [lines]
    body = shape(slide, sid).text_frame._txBody
    paras = body.findall(qn("a:p"))
    proto = paras[0]
    for p in paras:
        body.remove(p)
    for line in lines:
        p = copy.deepcopy(proto)
        runs = p.findall(qn("a:r"))
        for extra in runs[1:] + p.findall(qn("a:fld")) + p.findall(qn("a:br")):
            p.remove(extra)
        if runs:
            runs[0].find(qn("a:t")).text = line
            if size:
                runs[0].get_or_add_rPr().set("sz", str(int(size * 100)))
        else:  # empty paragraph in the template: add a run
            r = p.makeelement(qn("a:r"), {})
            t = r.makeelement(qn("a:t"), {})
            t.text = line
            r.append(t)
            end = p.find(qn("a:endParaRPr"))
            (end.addprevious(r) if end is not None else p.append(r))
        body.append(p)


def clone(slide, sid, new_id, dy=0.0):
    """Duplicate a template shape (keeps its styling), shifted down by dy inches."""
    el = copy.deepcopy(shape(slide, sid)._element)
    el.find(qn("p:nvSpPr")).find(qn("p:cNvPr")).set("id", str(new_id))
    slide.shapes._spTree.append(el)
    sh = shape(slide, new_id)
    sh.top = sh.top + Inches(dy)
    return sh


def subtitle(slide, text, x=0.78, w=8.44, y=1.02, align=None):
    return textbox(slide, x, y, w, 0.4, [(text, {"size": 13, "color": "404040"})],
                   align=PP_ALIGN.CENTER if align is None else align, name="Subtitle")


def card(slide, x, y, w, h, runs, name):
    """White rounded card with text."""
    from pptx.enum.shapes import MSO_SHAPE
    c = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    c.name = name
    c.adjustments[0] = 0.12
    c.fill.solid(); c.fill.fore_color.rgb = RGBColor.from_string("FFFFFF")
    c.line.fill.background()
    c.shadow.inherit = False
    tf = c.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = Inches(0.12)
    tf.margin_top = tf.margin_bottom = Inches(0.08)
    for i, (text, opt) in enumerate(runs):
        para = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        r = para.add_run(); r.text = text
        r.font.name = opt.get("font", "Karla"); r.font.size = Pt(opt.get("size", 12))
        r.font.bold = opt.get("bold", False)
        r.font.color.rgb = RGBColor.from_string(opt.get("color", DARK))
        para.space_after = Pt(3)
    return c


def notes(slide, text):
    slide.notes_slide.notes_text_frame.text = text


def textbox(slide, x, y, w, h, runs, size=14, color=DARK, font="Karla", bold=False, align=None, name=None):
    """Add a text box; runs = list of lines (str) or (str, dict) tuples."""
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    if name:
        tb.name = name
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = 0
    for i, item in enumerate(runs):
        text, opt = (item, {}) if isinstance(item, str) else item
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        if align:
            p.alignment = align
        r = p.add_run()
        r.text = text
        f = r.font
        f.name = opt.get("font", font)
        f.size = Pt(opt.get("size", size))
        f.bold = opt.get("bold", bold)
        f.color.rgb = RGBColor.from_string(opt.get("color", color))
        p.space_after = Pt(opt.get("space", 4))
        if opt.get("bullet"):
            pPr = p._p.get_or_add_pPr()
            pPr.set("marL", "228600")
            pPr.set("indent", "-228600")
            bu = pPr.makeelement(qn("a:buChar"), {"char": "•"})
            pPr.append(bu)
    return tb


def style_chart(chart, size=10):
    chart.font.size = Pt(size)
    chart.font.name = "Karla"
    chart.font.color.rgb = RGBColor.from_string(DARK)


# ---------------------------------------------------------------- PART 1 (slides 1-4)
s = S[0]  # 1 Title
set_text(s, 698, "HOMOLOGY LEAKAGE")
set_text(s, 699, "How much does sequence similarity inflate localisation accuracy?")
textbox(s, 0.78, 5.1, 5.2, 0.35, [("Hasnat Ahmed · Muhammad Basil · Sameer Raza  |  BCS 7A",
                                    {"size": 11, "color": BLUE})], name="Group members")
notes(s, "PRESENTER: Part 1.\n"
         "Good morning. Our project asks one simple question: when people test a protein localisation predictor, "
         "are the reported accuracies honest? We show that the usual way of testing (a random split) makes models look "
         "better than they really are, and we measure by how much. I will explain the problem and our data, "
         "Basil will explain the method and the main result, and Sameer will go deeper into the results and conclude.")

s = S[1]  # 2 Contents
set_text(s, 746, "TABLE OF CONTENTS")
set_text(s, 747, "THE PROBLEM")
set_text(s, 748, "Problem, data, past research (Hasnat)")
set_text(s, 750, "MAIN RESULT")
set_text(s, 751, "Pipeline, models, the leakage gap (Basil)")
set_text(s, 753, "DEEPER LOOK")
set_text(s, 754, "Similarity bins, external test, limits (Sameer)")
set_text(s, 756, "CONCLUSION")
set_text(s, 757, "What it means and the take-home (Sameer)")
notes(s, "PRESENTER: Part 1.\n"
         "Here is the plan. Part one: the problem and the data. Part two: how we measured it and the main result. "
         "Part three: a closer look at the results, an external check, the limitations, and our conclusion.")

s = S[2]  # 3 Introduction / problem
set_text(s, 780, "THE PROBLEM")
set_text(s, 779, ["Proteins come in families of similar sequences (homologs). A random split leaves a close "
                  "relative of most test proteins in training, so a model can remember instead of learn.",
                  "Result: reported accuracy overstates performance on new protein families. "
                  "We measure by how much."], size=14)
sh = shape(s, 779); sh.left, sh.width, sh.height = Inches(2.2), Inches(5.6), Inches(1.8)
notes(s, "PRESENTER: Part 1.\n"
         "Where a protein lives in the cell (nucleus, mitochondrion, cell membrane...) tells us a lot about its job, "
         "so predicting it from the sequence is a classic bioinformatics task.\n"
         "To test a predictor we split proteins into a training set and a test set. The problem: proteins come in "
         "families of similar sequences, called homologs. With a random split, most test proteins still have a close "
         "relative in the training set. A model can then just 'remember' that relative's location, like a student who "
         "saw the exam questions before. The score looks great, but on a truly new protein family it is worse. "
         "This is called homology leakage. Our goal: measure how big this effect is.")

s = S[3]  # 4 Data and the two splits
set_text(s, 831, "OUR DATA AND TWO SPLITS")
set_text(s, 832, "DATA", size=16)
set_text(s, 833, "DeepLoc 2.0: 17,786 proteins with one known location in 5 compartments")
set_text(s, 834, "RANDOM SPLIT", size=16)
set_text(s, 835, "Mix everything, then 80% train / 20% test. Repeated 5 times")
set_text(s, 836, "SIMILARITY-AWARE", size=16)
set_text(s, 837, "Train on 4 DeepLoc partitions, test on the 5th. Similar proteins stay together")
notes(s, "PRESENTER: Part 1.\n"
         "Our data is the public DeepLoc 2.0 dataset. We kept proteins with exactly one known location, in the five "
         "biggest compartments: nucleus, cytoplasm, extracellular, cell membrane and mitochondrion. That gives "
         "17,786 proteins. Every protein we removed is written down with the reason.\n"
         "We test every model in two ways. Random split: shuffle all proteins and keep 20 percent for testing, done "
         "with 5 different random seeds. Similarity-aware split: the DeepLoc authors already grouped similar proteins "
         "into 5 partitions, so we train on 4 partitions and test on the fifth, and rotate. Here a test protein "
         "rarely has a close relative in training.\n"
         "The difference between the two scores is what we call the leakage gap. Next, the research we build on.")

# ---------------------------------------------------------------- PART 2 (slides 5-8)
s = S[4]  # 5 Pipeline
set_text(s, 1220, "OUR PIPELINE")
set_text(s, 1222, "CLEAN DATA")
set_text(s, 1223, "One location, 5 classes, removals logged")
set_text(s, 1228, "SPLIT")
set_text(s, 1229, "5 random + 5 partition splits")
set_text(s, 1224, "SIMILARITY")
set_text(s, 1225, "MMseqs2 finds the closest training relative")
set_text(s, 1230, "TRAIN")
set_text(s, 1231, "Training data only, tuned by inner CV")
set_text(s, 1226, "COMPARE")
set_text(s, 1227, "Gap = random score minus partition score")
notes(s, "PRESENTER: Part 2.\n"
         "Our pipeline has five steps and runs with one command.\n"
         "One: clean the data. Two: make the ten splits, five random and five by partition. Three: for every test "
         "protein, the tool MMseqs2 searches the training set and reports how similar its closest relative is, as "
         "percent sequence identity. Four: train the models, using only the training data; settings are chosen by "
         "cross-validation inside the training set, never on the test set. Five: compare the scores. "
         "Leakage gap = random-split score minus similarity-aware score. A big gap means the model relied on relatives.")

s = S[5]  # 6 Features and models
set_text(s, 808, "FEATURES AND MODELS")
set_text(s, 809, "COMPOSITION", size=16)
set_text(s, 810, "Share of each amino acid and pair: 420 numbers")
set_text(s, 811, "ESM-2", size=16)
set_text(s, 812, "Protein language model: 320 numbers per protein")
set_text(s, 813, "COPY-NEIGHBOUR", size=16)
set_text(s, 814, "Copies the label of the most similar training protein")
set_text(s, 815, "LOGISTIC REG.", size=16)
set_text(s, 816, "Simple linear model: weighs the features")
set_text(s, 817, "RANDOM FOREST", size=16)
set_text(s, 818, "500 decision trees vote; more flexible")
set_text(s, 819, "3 METRICS", size=16)
set_text(s, 820, "Accuracy, macro-F1 and MCC, always together")
notes(s, "PRESENTER: Part 2.\n"
         "We describe each protein in two ways. Composition: what fraction of the sequence is each amino acid, and "
         "each pair of neighbouring amino acids, 420 numbers. ESM-2: a small protein language model, like ChatGPT "
         "but trained on protein sequences, which turns a sequence into 320 numbers.\n"
         "Models: Logistic Regression is a simple linear model. Random Forest is 500 decision trees voting, more "
         "flexible. And a baseline we call Homology nearest neighbour, or copy-neighbour: it learns nothing, it just "
         "copies the location of the most similar training protein. It shows how far you get by similarity alone.\n"
         "We always report three metrics together: accuracy, macro-F1, which treats every class equally, and MCC, "
         "which is fair when classes have different sizes.")

s = S[6]  # 7 How close are test proteins
set_text(s, 1475, "HOW CLOSE ARE TEST PROTEINS?")
set_text(s, 1480, "12.6%")
set_text(s, 1481, "1.2%")
# the template's pie slices were fixed at 75% / 90%: redraw them at the real shares (clockwise from 12 o'clock)
for pie_id, share in [(1473, 0.126), (1470, 0.012)]:
    av = shape(s, pie_id)._element.spPr.find(qn("a:prstGeom")).find(qn("a:avLst"))
    for gd in list(av):
        av.remove(gd)
    start = 16200000  # 270 degrees = top, in 60000ths of a degree
    for name, val in [("adj1", start), ("adj2", int(start + share * 21600000) % 21600000)]:
        av.append(av.makeelement(qn("a:gd"), {"name": name, "fmla": f"val {val}"}))
# centre numbers: the orphan placeholder has no style, so set font, size and colour explicitly
for num_id, col in [(1480, GREEN), (1481, BLUE)]:
    rpr = shape(s, num_id).text_frame.paragraphs[0].runs[0].font
    rpr.size, rpr.bold, rpr.name = Pt(26), True, "Cabin"
    rpr.color.rgb = RGBColor.from_string(col)
set_text(s, 1476, "RANDOM SPLIT", size=16)
set_text(s, 1477, "of test proteins have a training relative that is more than 90% identical")
set_text(s, 1478, "SIMILARITY-AWARE", size=16)
set_text(s, 1479, "only about 1 in 80. Most test proteins have no close relative")
notes(s, "PRESENTER: Part 2.\n"
         "First, we checked how close test proteins are to the training set. In the random split, 12.6 percent of "
         "test proteins, about 1 in 8, have a training protein that is more than 90 percent identical: almost a copy. "
         "In the similarity-aware split it is only 1.2 percent, about 1 in 80. The average identity to the closest "
         "relative is 54 percent versus 36 percent.\n"
         "Small honest note: DeepLoc says its partitions share at most 30 percent identity, but our sensitive search "
         "still finds some higher hits. Most are short partial matches, and many of the near-copies are different "
         "versions (isoforms) of the same gene. We report this openly.")

s = S[7]  # 8 Main result chart
set_text(s, 1426, "THE LEAKAGE GAP")
delete(s, *[1427, 1428, 1429, 1430, 1431, 1432, 1433, 1434, 1435, 1436, 1437, 1438, 1439,
            1440, 1441, 1442, 1443, 1461, 1462, 1463, 1464])
models = ["Copy-neighbour", "LogReg\ncomposition", "Forest\ncomposition", "LogReg\nESM-2", "Forest\nESM-2"]
cd = CategoryChartData()
cd.categories = models
cd.add_series("Random split", (0.774, 0.579, 0.646, 0.769, 0.776))
cd.add_series("Similarity-aware split", (0.607, 0.562, 0.580, 0.751, 0.727))
gf = s.shapes.add_chart(XL_CHART_TYPE.COLUMN_CLUSTERED, Inches(0.6), Inches(1.45), Inches(5.9), Inches(3.85), cd)
gf.name = "Accuracy chart"
ch = gf.chart
style_chart(ch)
ch.has_title = True
ch.chart_title.text_frame.text = "Accuracy"
ch.chart_title.text_frame.paragraphs[0].runs[0].font.size = Pt(12)
ch.chart_title.text_frame.paragraphs[0].runs[0].font.bold = True
ch.has_legend = True
ch.legend.position = XL_LEGEND_POSITION.BOTTOM
ch.legend.include_in_layout = False
va = ch.value_axis
va.minimum_scale, va.maximum_scale = 0.0, 1.0
va.major_gridlines.format.line.color.rgb = RGBColor.from_string("D9D9D9")
va.tick_labels.number_format, va.tick_labels.number_format_is_linked = "0.0", False
va.format.line.fill.background()
ch.category_axis.format.line.color.rgb = RGBColor.from_string(GREY)
plot = ch.plots[0]
plot.gap_width, plot.overlap = 60, 0
plot.has_data_labels = True
dl = plot.data_labels
dl.number_format, dl.number_format_is_linked = "0.00", False
dl.position = XL_LABEL_POSITION.OUTSIDE_END
dl.font.size = Pt(9)
for ser, col in zip(plot.series, [BLUE, GREEN]):
    ser.format.fill.solid()
    ser.format.fill.fore_color.rgb = RGBColor.from_string(col)
textbox(s, 6.85, 1.45, 2.55, 3.6, [
    ("+0.17", {"font": "Cabin", "size": 40, "bold": True, "color": BLUE, "space": 0}),
    ("gap of the copy-neighbour baseline (22% relative): similarity alone", {"size": 13, "space": 12}),
    ("+0.02 to +0.07", {"font": "Cabin", "size": 24, "bold": True, "color": GREEN, "space": 0}),
    ("gap of the learned models; flexible forests leak more than linear models", {"size": 13, "space": 10}),
    ("Macro-F1 and MCC agree: all 15 gaps are above zero (95% bootstrap CI)", {"size": 12, "color": "404040"}),
], name="Gap callouts")
notes(s, "PRESENTER: Part 2.\n"
         "This is the main result. Blue bars: accuracy on the random split. Green bars: accuracy on the "
         "similarity-aware split. Every model drops, so random splits really do inflate the scores.\n"
         "The biggest drop is the copy-neighbour baseline: 0.77 down to 0.61, a gap of 0.17. Notice that on the random "
         "split this baseline, which learns nothing, looks as good as the ESM-2 models. Only the honest split shows "
         "that ESM-2 is really better: 0.73 to 0.75 versus 0.61.\n"
         "The learned models drop by 0.02 to 0.07. Random forests drop more than logistic regression, because "
         "flexible models can memorise individual proteins. Macro-F1 and MCC show the same pattern, the gaps are all "
         "above zero, and the spread across splits is small. Now Sameer will look at why.")

# ---------------------------------------------------------------- PART 3 (slides 9-12)
s = S[8]  # 9 Accuracy vs identity
set_text(s, 1341, "MORE SIMILAR = EASIER")
delete(s, 1346, 1347)
cd = CategoryChartData()
cd.categories = ["<30% / none", "30-50%", "50-90%", "≥90%"]
cd.add_series("Copy-neighbour", (0.578, 0.732, 0.897, 0.899))
cd.add_series("Forest, composition", (0.520, 0.572, 0.715, 0.886))
cd.add_series("LogReg, ESM-2", (0.703, 0.745, 0.817, 0.823))
gf = s.shapes.add_chart(XL_CHART_TYPE.LINE_MARKERS, Inches(0.6), Inches(1.45), Inches(5.6), Inches(3.85), cd)
gf.name = "Identity chart"
ch = gf.chart
style_chart(ch)
ch.has_title = True
ch.chart_title.text_frame.text = "Accuracy"
ch.chart_title.text_frame.paragraphs[0].runs[0].font.size = Pt(11)
ch.chart_title.text_frame.paragraphs[0].runs[0].font.bold = True
ch.has_legend = True
ch.legend.position = XL_LEGEND_POSITION.BOTTOM
ch.legend.include_in_layout = False
va = ch.value_axis
va.minimum_scale, va.maximum_scale = 0.4, 1.0
va.major_gridlines.format.line.color.rgb = RGBColor.from_string("D9D9D9")
va.tick_labels.number_format, va.tick_labels.number_format_is_linked = "0.0", False
va.format.line.fill.background()
ch.category_axis.format.line.color.rgb = RGBColor.from_string(GREY)
for ser, col in zip(ch.plots[0].series, [BLUE, GREEN, LIGHT]):
    ser.format.line.color.rgb = RGBColor.from_string(col)
    ser.format.line.width = Pt(2.5)
    ser.smooth = False
    ser.marker.format.fill.solid()
    ser.marker.format.fill.fore_color.rgb = RGBColor.from_string(col)
    ser.marker.format.line.color.rgb = RGBColor.from_string(col)
delete(s, 1348, 1349)  # coloured squares looked like chart legend keys
set_text(s, 1342, "RANDOM SPLIT", size=16)
set_text(s, 1343, "44% of test proteins have a relative with ≥50% identity")
set_text(s, 1344, "SIMILARITY-AWARE", size=16)
set_text(s, 1345, "Only 9.5%. Within a bin, both splits score about the same")
notes(s, "PRESENTER: Part 3.\n"
         "Why does the random split score higher? We grouped test proteins by how similar their closest training "
         "protein is. The chart shows the random split: the more similar the relative, the higher the accuracy. "
         "The copy-neighbour goes from 0.58 to 0.90, the forest on composition from 0.52 to 0.89, it basically "
         "recognises near-copies. The ESM-2 model rises the least, it relies less on relatives.\n"
         "The key point: in the random split, 44 percent of test proteins are in the two high-similarity groups; in "
         "the similarity-aware split only 10 percent. Within the same group, the two splits give almost the same "
         "accuracy. So the leakage gap comes mainly from the random test set containing many more easy, close-relative proteins.")

s = S[9]  # 10 HPA external check
set_text(s, 1048, "EXTERNAL CHECK: HPA")
set_text(s, 1049, "TESTED ONCE")
set_text(s, 1050, "1,260 human proteins, never used for tuning")
set_text(s, 1051, "SCORES DROP")
set_text(s, 1052, "ESM-2 about 0.50, composition about 0.34")
set_text(s, 1053, "WHY?")
set_text(s, 1054, "Short HPA proteins get called 'secreted'")
set_text(s, 1055, "BEST HERE")
set_text(s, 1056, "Copy-neighbour 0.59, helped by close relatives")
notes(s, "PRESENTER: Part 3.\n"
         "As an external check we used the Human Protein Atlas test set released with DeepLoc 2.0. We trained the "
         "final models once on all DeepLoc data and tested once, with no tuning on this set. It has no extracellular "
         "proteins, so we score it on four classes.\n"
         "All models score lower here. ESM-2 models reach about 0.50 accuracy, composition models about 0.34. "
         "We investigated: HPA sequences are much shorter, median 174 amino acids versus 437 in DeepLoc. In DeepLoc, "
         "most very short proteins are extracellular, so the composition models learned 'short means secreted' and "
         "wrongly predict extracellular for many short HPA proteins. On longer HPA proteins they are close to their "
         "DeepLoc level. The copy-neighbour is best on HPA, 0.59, helped by 51 proteins with a near-identical relative. "
         "So HPA mostly shows a different kind of dataset shift, not a clean repeat of our gap.")

s = S[10]  # 11 Limitations
set_text(s, 1063, "LIMITATIONS")
set_text(s, 1067, "LIMIT 1")
set_text(s, 1068, "SIMPLE SET-UP")
set_text(s, 1069, "Basic features and models; one label, 5 classes")
set_text(s, 1070, "LIMIT 2")
set_text(s, 1071, "IDENTITY = PROXY")
set_text(s, 1072, "Identity only estimates family; a few relatives remain")
set_text(s, 1073, "LIMIT 3")
set_text(s, 1074, "ONE DATASET")
set_text(s, 1075, "Only DeepLoc; HPA is small and differs")
notes(s, "PRESENTER: Part 3.\n"
         "Three main limitations. One: a simple setup, basic features and models, and we only used proteins with one "
         "location in five compartments; real proteins are often in several places. Two: sequence identity from "
         "MMseqs2 is only an estimate of family relationship, and the DeepLoc partitions still contain a few close "
         "relatives such as isoforms, so if anything our gap is a slight underestimate. Three: one main dataset; the "
         "external HPA set is small and different in other ways. Also, ESM-2 8M is the smallest version of the model, "
         "and very long proteins were cut to 1,022 amino acids.")

s = S[11]  # 12 Conclusions
set_text(s, 1660, "CONCLUSIONS")
set_text(s, 1661, "Random splits inflate every model, by up to 0.17 accuracy. Always test on "
                  "similarity-aware splits and report a copy-neighbour baseline.")
notes(s, "PRESENTER: Part 3.\n"
         "To conclude: random splits inflate the accuracy of every model we tested. Similarity alone is worth 0.17 "
         "accuracy, and under a random split a model that learns nothing looks as good as a protein language model. "
         "The ESM-2 language model features generalise best, about 0.75 accuracy on unseen protein families.\n"
         "Our advice: always evaluate on a similarity-aware split, and always show a copy-the-closest-relative "
         "baseline next to your model. We also built a small reusable tool that makes such leakage-free splits for "
         "any labelled protein FASTA file. Everything is reproducible with one command. Thank you.")

s = S[12]  # Thanks
set_text(s, 1901, "THANKS!")
set_text(s, 1913, "DO YOU HAVE ANY QUESTIONS?")
set_text(s, 1900, ["Hasnat Ahmed (23L-2527)", "Muhammad Basil (23L-0625)", "Sameer Raza (20L-2165)"])
delete(s, 1914)
notes(s, "Questions. Slidesgo template credit slide (keep for attribution).")


# ---------------------------------------------------------------- extra detail bands
MUTED = "404040"
s = S[3]
textbox(s, 0.8, 4.78, 8.0, 0.65, [
    ("Nucleus 5,458 · Cytoplasm 4,571 · Extracellular 2,936 · Membrane 2,766 · Mitochondrion 2,055",
     {"size": 12, "bold": True, "color": BLUE, "space": 2}),
    ("Removed and logged: 6,684 multi-location, 3,799 other compartments, 34 with non-standard residues",
     {"size": 12, "color": MUTED})], align=PP_ALIGN.CENTER, name="Class counts")
s = S[4]
textbox(s, 1.5, 4.88, 6.1, 0.5, [
    ("One command · fixed seeds · 34 tests · no tuning on test data",
     {"size": 12, "color": MUTED})], align=PP_ALIGN.CENTER, name="Pipeline facts")
s = S[6]
textbox(s, 1.2, 4.95, 7.6, 0.5, [
    ("Mean identity to closest training protein: 54% vs 36%   ·   above 50% identity: 44% vs 9%",
     {"size": 13, "bold": True, "color": BLUE})], align=PP_ALIGN.CENTER, name="Identity facts")
s = S[9]
textbox(s, 1.5, 4.88, 4.8, 0.55, [
    ("HPA has no Extracellular proteins, yet the composition forest predicts Extracellular 497 times "
     "(median length 174 aa vs 437 in DeepLoc)",
     {"size": 12, "color": MUTED})], name="HPA facts")
s = S[10]
textbox(s, 1.5, 4.85, 6.1, 0.5, [
    ("Also: ESM-2 8M is the smallest ESM-2 model, long proteins were cut at 1,022 residues, "
     "and only one tuning round was run", {"size": 12, "color": MUTED})], align=PP_ALIGN.CENTER, name="More limits")
s = S[11]
set_text(s, 1661, "Random splits inflate every model, by up to 0.17 accuracy.")
delete(s, 1662)  # rocket doodle would sit under the takeaways
shape(s, 1660).top = Inches(1.6)
shape(s, 1661).top, shape(s, 1661).height = Inches(2.2), Inches(0.75)
textbox(s, 5.95, 3.0, 3.3, 2.0, [
    ("On random splits, copy-neighbour looks as good as ESM-2", {"size": 13, "bullet": True, "space": 6}),
    ("ESM-2 generalises best: 0.75 on unseen families", {"size": 13, "bullet": True, "space": 6}),
    ("Test on similarity-aware splits and report a copy-neighbour baseline", {"size": 13, "bullet": True, "space": 6}),
    ("Our split tool and pipeline are reusable", {"size": 13, "bullet": True}),
], name="Takeaways")


# ---------------------------------------------------------------- fuller slides
s = S[0]
textbox(s, 0.9, 4.1, 3.9, 0.35, [("17,786 proteins · 5 compartments · 10 splits · 5 models",
                                  {"size": 11, "bold": True, "color": GREEN})], name="Key facts")
s = S[1]
textbox(s, 1.5, 4.62, 6.6, 0.4, [("Question: how much does sequence similarity inflate localisation accuracy?", {"size": 12, "color": "404040"})],
        align=PP_ALIGN.CENTER, name="Question")
s = S[2]
sh = shape(s, 779); sh.left, sh.width = Inches(2.45), Inches(5.1)
card(s, 0.3, 3.45, 1.95, 1.3, [("HOMOLOG", {"bold": True, "color": BLUE, "font": "Cabin", "size": 13}),
                               ("A protein from the same family, with a similar sequence", {"size": 11})], "Homolog card")
card(s, 7.75, 3.65, 1.95, 1.45, [("EXAMPLE", {"bold": True, "color": BLUE, "font": "Cabin", "size": 13}),
                                 ("Copying a ≥90% identical relative's location is right 90% of the time",
                                  {"size": 11})], "Example card")
s = S[3]
subtitle(s, "DeepLoc 2.0 SwissProt set + its Human Protein Atlas test set; one location per protein")
s = S[4]
subtitle(s, "Raw CSV to leakage gap: every step is a script, every setting lives in config.yaml")
for x, txt in [(0.95, "10,517 removed, all logged"),
               (4.07, "Best hit by bit score"),
               (7.18, "3 metrics + bootstrap CI")]:
    textbox(s, x + 0.17, 3.7, 1.53, 0.8, [(txt, {"size": 12, "color": GREEN, "bold": True})],
            align=PP_ALIGN.CENTER, name="Step detail")
s = S[5]
subtitle(s, "Two ways to describe a protein × two learners, plus a baseline that learns nothing")
s = S[6]
subtitle(s, "MMseqs2 searched all 35,576 test proteins against their own training set")
s = S[7]
subtitle(s, "Mean of 5 splits per side; spread across splits is small (std ≤ 0.025)")
s = S[8]
subtitle(s, "Random split: test proteins grouped by identity to their closest training protein")
for sid, top in [(1342, 1.45), (1343, 1.8), (1344, 2.68), (1345, 3.03)]:
    shape(s, sid).top = Inches(top)
clone(s, 1344, 5001, dy=1.2)
clone(s, 1345, 5002, dy=1.2)
set_text(s, 5001, "BIGGEST RISE", size=16)
set_text(s, 5002, "Forest, composition: 0.52 → 0.89")
s = S[9]
subtitle(s, "Independent, experimentally checked human proteins released with DeepLoc 2.0",
         x=0.78, w=4.4, y=1.0, align=PP_ALIGN.LEFT)
s = S[10]
subtitle(s, "What our numbers can and cannot tell you")

# ---------------------------------------------------------------- new slide: papers (template 19)
s = S[13]
set_text(s, 1354, "RESEARCH WE BUILD ON")
delete(s, 1355)
papers = [
    ("DeepLoc 2.0", "Thumuluri et al., 2022 · Nucleic Acids Research", "Gave us the protein data and the 5 partitions"),
    ("DeepLoc", "Almagro Armenteros et al., 2017 · Bioinformatics", "First deep-learning location predictor: our starting point"),
    ("MMseqs2", "Steinegger & Söding, 2017 · Nature Biotechnology", "Tool that measures how similar two proteins are"),
    ("ESM-2", "Lin et al., 2023 · Science", "Protein language model: turns a sequence into 320 numbers"),
    ("Data leakage", "Bernett et al., 2024 · Nature Methods", "Explains why leakage makes scores too good"),
    ("DataSAIL", "Joeres et al., 2025 · Nature Communications", "Idea of splitting by similarity: inspired our split tool"),
]
gf = s.shapes.add_table(len(papers) + 1, 3, Inches(0.78), Inches(1.3), Inches(8.44), Inches(3.75))
gf.name = "Papers table"
tbl = gf.table
for j, wdt in enumerate([1.5, 3.3, 3.64]):
    tbl.columns[j].width = Inches(wdt)
tbl.first_row = True
tbl.horz_banding = False
def fill_cell(cell, text, size, bold, color, bg):
    cell.text = ""
    r = cell.text_frame.paragraphs[0].add_run(); r.text = text
    r.font.size, r.font.bold, r.font.name = Pt(size), bold, "Karla"
    r.font.color.rgb = RGBColor.from_string(color)
    cell.fill.solid(); cell.fill.fore_color.rgb = RGBColor.from_string(bg)
    cell.margin_left = cell.margin_right = Inches(0.1)
    cell.margin_top = cell.margin_bottom = Inches(0.04)
    from pptx.enum.text import MSO_ANCHOR
    cell.vertical_anchor = MSO_ANCHOR.MIDDLE
for j, h in enumerate(["PAPER", "WHO, WHEN, WHERE", "WHY WE USED IT"]):
    fill_cell(tbl.cell(0, j), h, 12, True, "FFFFFF", GREEN)
for i, (name, ref, why) in enumerate(papers, start=1):
    bg = "FFFFFF" if i % 2 else "F4F7F5"
    fill_cell(tbl.cell(i, 0), name, 13, True, BLUE, bg)
    fill_cell(tbl.cell(i, 1), ref, 11, False, "404040", bg)
    fill_cell(tbl.cell(i, 2), why, 12, False, DARK, bg)
notes(s, "PRESENTER: Part 1.\n"
         "We did not start from zero. Six papers helped us.\n"
         "DeepLoc 2.0 gave us the data: the proteins, their locations, and the 5 groups of similar proteins. "
         "The first DeepLoc paper, from 2017, showed that deep learning can predict location; it is our starting point.\n"
         "MMseqs2 is the tool we used to check how similar two proteins are. "
         "ESM-2 is a protein language model, like ChatGPT but for proteins; it turns each protein into 320 numbers.\n"
         "The Nature Methods paper by Bernett and others explains why data leakage makes results look too good. "
         "DataSAIL showed how to split data by similarity, and it inspired our own split tool.")

# ---------------------------------------------------------------- new slide: what we add (template 9)
s = S[14]
set_text(s, 945, "WHAT OUR PROJECT ADDS")
delete(s, 951, 954, 955, 956, 957, 958, 966, 967)
el = shape(s, 950); el.left, el.width = Inches(1.02), Inches(2.5)
clone(s, 947, 5101, dy=1.8)
set_text(s, 946, "WE MEASURED IT", size=16)
set_text(s, 947, "Leakage adds up to 0.17 accuracy, shown for 5 models and 3 scores")
set_text(s, 948, "FAIR BASELINE", size=16)
set_text(s, 949, "Copy-neighbour shows what similarity alone gives")
set_text(s, 950, "HIDDEN RELATIVES", size=16)
set_text(s, 5101, "151 gene versions (isoforms) cross DeepLoc's partitions")
set_text(s, 952, "REUSABLE TOOL", size=16)
set_text(s, 953, "Makes leakage-free splits for any protein file")
for sid in (947, 949, 5101, 953):
    for para in shape(s, sid).text_frame.paragraphs:
        for r in para.runs:
            r.font.name = "Karla"
            r.font.color.rgb = RGBColor.from_string(DARK)
subtitle(s, "What is new compared with the papers we build on")
textbox(s, 1.5, 4.85, 7.0, 0.4, [("The whole project reruns with one command and gives exactly the same results",
                                  {"size": 12, "color": "404040"})], align=PP_ALIGN.CENTER, name="Reproducible")
notes(s, "PRESENTER: Part 1.\n"
         "So what is new in our project? Four things.\n"
         "One: we measured the problem. Leakage adds up to 0.17 accuracy, and we show it for 5 models and 3 scores.\n"
         "Two: a fair baseline. The copy-neighbour model just copies the closest relative's answer. It shows how much "
         "you get from similarity alone, so you can see if a real model is any better.\n"
         "Three: hidden relatives. Even inside DeepLoc's careful groups, we found 151 versions of the same gene "
         "(isoforms) placed in different groups.\n"
         "Four: a reusable tool. Anyone can use it to make leakage-free splits for their own protein file.\n"
         "And everything reruns with one command and gives exactly the same numbers. "
         "Now Basil will show how our pipeline works.")

# move the two new slides to positions 5 and 6
lst = prs.slides._sldIdLst
ids = list(lst)
for e in ids:
    lst.remove(e)
for e in ids[:4] + ids[13:15] + ids[4:13]:
    lst.append(e)

prs.save(OUT)
print("saved", OUT)
