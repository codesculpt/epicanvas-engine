# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# The table styles of journals and style guides: what each one asks for, and where that was read.
# table_format.R turns a result into a table in one of these styles.
#
# The rules were read on 28 December 2026 from the pages in `src`. In `facts`, a sentence that starts
# with ~ is not in the instructions but was seen in tables the journal has printed. A point without a
# fact is not covered by the instructions we could read: the app says so, and Epicanvas's own form is
# used there. To correct a style, change its settings and its fact together.
#
# Everything here is in our own words, and no publisher has reviewed it.

STYLES_READ <- "2026-12-28"
STYLE_TOPICS <- c("Title", "Lines", "Headings", "Alignment", "Footnotes", "Numbers", "P values", "Intervals", "Empty cells", "Font")
DG <- "\u2020"; DD <- "\u2021"; SE_ <- "\u00a7"; PI_ <- "\u00b6"; BAR <- "\u2016"; EN <- "\u2013"; THIN <- "\u2009"
twice <- function(x) c(x, paste0(x, x))

# What a style does unless it says otherwise.
STYLE_BASE <- list(
  # Title: the label, what follows the number, bold and italic for number and title, case, full stop, title on its own line.
  cap = list(label = "Table", roman = FALSE, after = ".", nb = TRUE, ni = FALSE, tb = FALSE, ti = FALSE, case = "sentence", stop = FALSE, line = FALSE, align = "left"),
  rules = list(top = 1, head = 0.5, bottom = 1, grid = FALSE),        # line widths in points
  font = "Arial", size = 9, cap_size = NULL, line = 1,
  head = list(b = TRUE, align = "values"), values = "center", groups = FALSE,
  # Footnote marks: "letters", "capitals" or a set of signs; first mark on the title; raised; a space before the note's text.
  marks = "letters", title_mark = FALSE, raised = TRUE, star_raised = TRUE, gap = FALSE,
  note = "", abbr = "Abbreviations: ", eq = ", ", order = c("abbr", "general", "marks"), oneline = FALSE,
  # P values: "two" is two decimals and three below 0.01, "three" always three, "sig2" two significant figures, "annals" its own steps.
  p = list(head = "P value", i = FALSE, zero = TRUE, form = "two"),
  ci = list(sep = " to ", neg = " to ", open = "(", close = ")"),
  dec = 2, zero = TRUE, dot = ".", thou = ",", thou_from = 1000, blank = "", count = "n (%)", pct = TRUE, pm = FALSE, sig = FALSE, stars = FALSE)

STYLES <- list()
# id, name and group; other names people search for; the id Inqerio gives the same style; settings that differ; facts; sources.
style <- function(id, name, group, also, inq, set, facts, src)
  STYLES[[id]] <<- c(list(id = id, name = name, group = group, also = also, inq = inq, facts = facts, src = src), utils::modifyList(STYLE_BASE, set))
DASH <- list(sep = EN, neg = " to "); HYPHEN <- list(sep = "-", neg = " to "); COMMA <- list(sep = ", ", neg = ", ")

.g <- "Style guides"
style("apa", "APA 7th edition", .g, "American Psychological Association, psychology, social science, nursing", "apa",
  list(cap = list(after = "", ti = TRUE, case = "title", line = TRUE), head = list(b = FALSE, align = "center"), font = "Times New Roman", size = 11, line = 1.5,
       note = "Note.", abbr = "", eq = " = ", order = c("general", "abbr", "marks"), oneline = TRUE, p = list(head = "p", i = TRUE, zero = FALSE, form = "three"), ci = list(sep = ", ", neg = ", ", open = "[", close = "]")),
  c(Title = "The number in bold, then the title on the next line in italics and title case.", Lines = "Above and below the table and under the headings. None between columns.",
    Headings = "Centred, in sentence case.", Alignment = "First column at the left, the others centred.", Footnotes = "A general note, then raised letters, then asterisks for probability.",
    Numbers = "Two decimals for most statistics.", `P values` = "Two or three decimals without the zero before the point, down to < .001.", Intervals = "In square brackets when both limits share a column.", Font = "The font of the paper."),
  c("Table setup" = "https://apastyle.apa.org/style-grammar-guidelines/tables-figures/tables", "Sample tables" = "https://apastyle.apa.org/style-grammar-guidelines/tables-figures/sample-tables", "Numbers and statistics guide" = "https://apastyle.apa.org/instructional-aids/numbers-statistics-guide.pdf"))
style("ama", "AMA 11th edition and JAMA journals", .g, "JAMA, JAMA Network Open, JAMA Internal Medicine, JAMA Pediatrics, Public Health Reports, American Medical Association", "american-medical-association",
  list(values = "left", head = list(align = "left"), p = list(i = TRUE, zero = FALSE), count = "No. (%)", pct = FALSE, blank = "NA", ci = HYPHEN),
  c(Title = "Short, 10 to 15 words.", Lines = "The author adds none beyond the table's own.", Headings = "Sentence case.", Alignment = "Cells at the left.", Footnotes = "Raised letters in order. Abbreviations are explained below the table.",
    Numbers = "No. (%), mean (SD) and median (IQR).", `P values` = "No zero before the point, as in P = .13.", Intervals = "The word to where a limit is negative.", `Empty cells` = "NA, not a blank."),
  c("JAMA Network Open, instructions" = "https://jamanetwork.com/pages/jama-network-open-instructions-for-authors", "AMA guide, Massachusetts General Hospital" = "https://libguides.massgeneral.org/AMA/formatting"))
style("vancouver", "Vancouver (ICMJE)", .g, "International Committee of Medical Journal Editors, Uniform Requirements, NLM", "vancouver",
  list(marks = twice(c("*", DG, DD, SE_, PI_)), abbr = "", eq = " = "),
  c(Title = "Short, and clear without the text.", Headings = "Short or abbreviated. Explanations go in footnotes.", Footnotes = "Letters or signs, whichever the journal uses. Epicanvas uses the signs here.", Numbers = "Say which measure of variation is given, such as SD or SE."),
  c("ICMJE recommendations, part IV" = "https://www.icmje.org/icmje-recommendations.pdf"))
style("chicago", "Chicago 18th edition", .g, "Chicago Manual of Style, Turabian, author-date", "chicago-author-date",
  list(cap = list(nb = FALSE), head = list(b = FALSE), font = "Times New Roman", size = 11, values = "decimal", note = "Note:", abbr = "", eq = " = ", order = c("general", "abbr", "marks"), oneline = TRUE, blank = "\u2026"),
  c(Title = "The number with a full stop, then the title in sentence or title case.", Lines = "Three: above, under the headings, below.", Headings = "Sentence case.", Alignment = "Numbers line up on the decimal point. Words are at the left.",
    Footnotes = "Source, then Note:, then raised letters, then asterisks for significance. Each ends with a full stop.", Numbers = "The same decimals all the way down a column.", `Empty cells` = "An ellipsis, or left empty."),
  c("University of Chicago Press, preparing tables" = "https://www.journals.uchicago.edu/journals/ssr/prep-table", "Chicago 18, Marianopolis College" = "https://libguides.marianopolis.edu/chicago18"))
style("mla", "MLA 9th edition", .g, "Modern Language Association, humanities", "modern-language-association",
  list(cap = list(after = "", nb = FALSE, case = "title", line = TRUE), head = list(b = FALSE), font = "Times New Roman", size = 12, line = 2, abbr = "", eq = ": "),
  c(Title = "The number at the left margin, then the title on the next line in title case.", Footnotes = "The source first, then raised lowercase letters.", Font = "Double spaced."),
  c("MLA tables, Purdue OWL" = "https://owl.purdue.edu/owl/research_and_citation/mla_style/mla_formatting_and_style_guide/mla_tables_figures_and_examples.html"))
style("harvard", "Harvard (Cite Them Right)", .g, "UK universities", "harvard-cite-them-right",
  list(cap = list(after = ":", tb = TRUE), abbr = "", eq = " = "),
  c(Title = "Above the table, with the source in it if the table is not your own. This comes from one university's guide: Cite Them Right gives no rules for how a table looks."),
  c("Using tables, UWE Bristol" = "https://www.uwe.ac.uk/-/media/uwe/documents/study/guidance-on-using-charts-figures-and-tables.pdf"))
style("ieee", "IEEE", .g, "engineering, computing, biomedical engineering", "ieee",
  list(cap = list(label = "TABLE", roman = TRUE, after = "", nb = FALSE, case = "upper", line = TRUE, align = "center"), font = "Times New Roman", size = 8, rules = list(top = 1.5, head = 1.5, bottom = 1.5), head = list(align = "center"), abbr = "", eq = " = ", thou = THIN, thou_from = 10000),
  c(Title = "TABLE and a Roman numeral, centred, then the title in capitals on the next line.", Lines = "Heavy lines above and below the headings and at the foot, from the guide of one IEEE society.", Headings = "Bold, from the same guide.", Numbers = "A zero before the point, and a thin space between thousands.", Font = "8 point."),
  c("IEEE tables, BCIT library" = "https://libguides.bcit.ca/IEEE/tables"))
style("asa", "ASA (American Sociological Association)", .g, "sociology", NULL,
  list(cap = list(case = "title"), head = list(b = FALSE), font = "Times New Roman", size = 11, dec = 3, zero = FALSE, p = list(zero = FALSE, form = "three"), note = "Notes:", abbr = "", eq = " = ", order = c("general", "abbr", "marks"), stars = TRUE, ci = DASH),
  c(Title = "Says what the data are and from when.", Headings = "Whole words, without abbreviations.", Footnotes = "Letters for explanations. Asterisks for significance: * .05, ** .01, *** .001.", Numbers = "Three decimals, without a zero before the point.", Intervals = "An en dash for ranges."),
  c("ASA style guide, Brandeis University" = "https://www.brandeis.edu/sociology/pdfs/asa-style-guide.pdf"))
style("cse", "CSE (Council of Science Editors)", .g, "biology, Scientific Style and Format", NULL,
  list(cap = list(after = ""), abbr = "", eq = ", ", thou = THIN, thou_from = 10000),
  c(Title = "The number, one space, and the title as a single phrase without a full stop.", Headings = "Every column has one."),
  c("CSE tables, Sierra College" = "https://www.sierracollege.edu/wp-content/uploads/2022/09/using-tables-and-figures-in-cse-format.pdf"))

.g <- "General medical journals"
style("nejm", "NEJM", .g, "New England Journal of Medicine", NULL,
  list(cap = list(tb = TRUE, case = "title", stop = TRUE), marks = c("*", DG, DD, SE_, PI_, BAR, "**", strrep(DG, 2), strrep(DD, 2)), title_mark = TRUE, gap = TRUE, order = c("marks", "abbr"), font = "Times New Roman", size = 11, line = 2,
       abbr = "", eq = " denotes ", count = "no. (%)", pct = FALSE, pm = TRUE),
  c(Title = "~A title in title case with a full stop.", Footnotes = "~* \u2020 \u2021 \u00a7 \u00b6 \u2016, with the asterisk on the title for the general note.", Numbers = "Two decimals for odds, risk and hazard ratios.", `P values` = "Two decimals above 0.01, three from 0.01 to 0.001, then P<0.001.", Font = "Double spaced, notes included."),
  c("NEJM, new manuscripts" = "https://www.nejm.org/author-center/new-manuscripts", "A printed example" = "https://pmc.ncbi.nlm.nih.gov/articles/PMC7383595/"))
style("lancet", "The Lancet", .g, "Lancet Global Health, Lancet Public Health, Lancet Infectious Diseases", "the-lancet",
  list(cap = list(after = ":", tb = TRUE), cap_size = 10, marks = c("*", DG, DD, SE_, PI_, "||", "**", strrep(DG, 2)), raised = FALSE, order = c("general", "abbr", "marks"), oneline = TRUE, font = "Times New Roman", size = 8, groups = TRUE,
       dot = "\u00b7", abbr = "", eq = "=", p = list(head = "p value", form = "sig2"), ci = DASH, thou = THIN, thou_from = 10000),
  c(Title = "Bold, 10 point.", Headings = "Headings inside the table are bold.", Footnotes = "~* \u2020 \u2021 \u00a7 \u00b6 || **, in one paragraph.", Numbers = "Raised decimal points, as in 23\u00b74. Means with SD, medians with IQR.", `P values` = "Two significant figures, down to p<0\u00b70001.",
    Intervals = "~An en dash, as in 0\u00b785 (0\u00b776\u20130\u00b794).", Font = "Times New Roman, 8 point, single spaced."),
  c("The Lancet, information for authors" = "https://www.thelancet.com/pb-assets/Lancet/authors/tl-info-for-authors-1690986041530.pdf", "A printed example" = "https://pmc.ncbi.nlm.nih.gov/articles/PMC8084355/"))
style("bmj", "The BMJ", .g, "British Medical Journal, BMJ Open, BMJ Global Health", "bmj",
  list(cap = list(after = " |"), marks = c("*", DG, DD, SE_, PI_, "**", strrep(DG, 2)), raised = FALSE, order = c("general", "abbr", "marks"), abbr = "", eq = "=", count = "No (%)", pct = FALSE, thou = THIN, thou_from = 10000),
  c(Title = "Short.", Headings = "Do not change halfway down a column.", Footnotes = "~* \u2020 \u2021 \u00a7 \u00b6 **.", Numbers = "The raw numbers beside percentages and P values. In print they read No (%).", Intervals = "~The word to, as in 0.75 (0.70 to 0.81)."),
  c("BMJ house style" = "https://www.bmj.com/about-bmj/resources-authors/house-style", "A printed example" = "https://pmc.ncbi.nlm.nih.gov/articles/PMC4233917/"))
style("annals", "Annals of Internal Medicine", .g, "American College of Physicians", NULL,
  list(marks = c("*", DG, DD, SE_, "||", PI_, "**", strrep(DG, 2), strrep(DD, 2)), abbr = "", eq = " = ", p = list(form = "annals")),
  c(Footnotes = "* \u2020 \u2021 \u00a7 || \u00b6 and doubles, never letters or numbers. Abbreviations are explained.", Numbers = "Mean (SD), not \u00b1.", `P values` = "Three decimals up to 0.20, two above it, down to < 0.001.", Intervals = "95% intervals."),
  c("Annals, information for authors (2025 copy)" = "https://pubrica.com/wp-content/uploads/2025/05/Annals-of-Internal-Medicine_Information-for-Authors.pdf"))
style("jci", "JCI", .g, "Journal of Clinical Investigation, JCI Insight", NULL,
  list(cap = list(after = ""), marks = "capitals", oneline = TRUE, head = list(b = FALSE), abbr = "", eq = ", "),
  c(Headings = "Only the first letter a capital, not bold.", Footnotes = "Raised capital letters, row by row, in one paragraph."),
  c("JCI, tables" = "https://www.jci.org/kiosks/publish/tables"))

.g <- "Epidemiology and public health"
style("aje", "American Journal of Epidemiology", .g, "AJE, Oxford University Press", NULL,
  list(cap = list(case = "title"), p = list(i = TRUE), ci = COMMA),
  c(Title = "Says who, where and when.", Lines = "A line under a heading that covers several columns.", Footnotes = "Abbreviations first, in alphabetical order and without a mark, then raised lowercase letters.", `P values` = "Capital italic P, at most two digits, never bold.", `Empty cells` = "Left blank, without a dash."),
  c("AJE, general instructions" = "https://academic.oup.com/aje/pages/General_Instructions"))
style("ije", "International Journal of Epidemiology", .g, "IJE, Oxford University Press", NULL,
  list(p = list(i = TRUE, form = "three"), ci = DASH, thou = THIN, thou_from = 10000, head = list(align = "left"), values = "left", abbr = ""),
  c(Title = "Sentence case.", Lines = "None between columns.", Headings = "Sentence case.", Footnotes = "Raised lowercase letters. Abbreviations are written out below.", Numbers = "A space between thousands from 10 000.", `P values` = "Exact, with a capital italic P."),
  c("IJE, instructions to authors" = "https://academic.oup.com/ije/pages/Instructions_To_Authors"))
style("epidemiology", "Epidemiology", .g, "LWW, Lippincott, Wolters Kluwer, Epidemiology journal", NULL,
  list(rules = list(top = 0.75, head = 0.75, bottom = 0), line = 2, font = "Times New Roman", size = 11, dec = "sig2", ci = COMMA, abbr = "", eq = " indicates "),
  c(Lines = "Only in the headings, no others.", Footnotes = "Lowercase letters in alphabetical order.", Numbers = "About two significant figures for ratios.", `P values` = "Sorting P values into categories is discouraged.", Font = "Double spaced."),
  c("Epidemiology, information for authors" = "https://edmgr.ovid.com/epid/accounts/ifauth.htm"))
style("ejph", "European Journal of Public Health", .g, "EJPH, EUPHA, Oxford University Press", NULL,
  list(head = list(b = FALSE), abbr = "", eq = ": ", ci = DASH),
  c(Footnotes = "Lowercase letters a, b, c. Abbreviations are explained.", `P values` = "Significance is not shown with bold or another font."),
  c("EJPH, instructions for authors" = "https://academic.oup.com/eurpub/pages/instructions_for_authors"))
style("ppe", "Paediatric and Perinatal Epidemiology", .g, "PPE, Wiley", NULL,
  list(ci = COMMA, rules = list(top = 0.75, bottom = 0.75), abbr = "", eq = ", "),
  c(Lines = "Horizontal only: above, below and between sections.", Headings = "The only text in bold.", Footnotes = "Raised lowercase letters.", Numbers = "Percentages with one decimal.", `P values` = "Discouraged.", Intervals = "Round brackets and a comma, as in 2.31 (1.90, 2.74)."),
  c("PPE, author guidelines" = "https://onlinelibrary.wiley.com/page/journal/13653016/homepage/forauthors.html"))
style("ajpm", "American Journal of Preventive Medicine", .g, "AJPM", NULL,
  list(rules = list(top = 0.5, head = 0.5, bottom = 0.5, grid = TRUE), sig = TRUE, p = list(head = "p-value"), abbr = "", eq = ", "),
  c(Title = "Fewer than 15 words, above the table.", Lines = "All cell borders on.", Headings = "Every column has one, the first included.", Footnotes = "Raised lowercase letters. Abbreviations in alphabetical order.", Numbers = "Counts as in 55 (50%).", `P values` = "Significant results in bold, with a note that says so. A zero before the point."),
  c("AJPM revision checklist" = "https://legacyfileshare.elsevier.com/promis_misc/AJPM%20Revision%20Checklist.pdf"))
style("pcd", "Preventing Chronic Disease", .g, "PCD, CDC", NULL,
  list(rules = list(top = 0.5, head = 0.5, bottom = 0.5, grid = TRUE), font = "Times New Roman", size = 10, p = list(i = TRUE, zero = FALSE), count = "No. (%)", pct = FALSE, blank = "\u2014", ci = DASH),
  c(Title = "Says who, where and when.", Lines = "The plain grid of Word's Table Grid.", Footnotes = "Abbreviations on the first line, then raised lowercase letters. No asterisks or daggers.", Numbers = "Three decimals at most.", `P values` = "Exact: two decimals from .01, three below it, down to P < .001.",
    Intervals = "In the same cell as the estimate.", `Empty cells` = "Explained in a footnote.", Font = "Times New Roman, 10 point."),
  c("PCD, manuscript requirements" = "https://www.cdc.gov/pcd/for_authors/manuscript_requirements.htm"))
style("jepi", "Journal of Epidemiology (Japan)", .g, "JE, Japan Epidemiological Association", NULL,
  list(ci = HYPHEN, p = list(form = "three")),
  c(Lines = "None between columns.", Footnotes = "Abbreviations in alphabetical order, then raised lowercase letters.", Numbers = "Mean (SD), not \u00b1.", `P values` = "Exact.", Intervals = "A hyphen, as in 1.20-1.90, or the word to where a limit is negative."),
  c("Journal of Epidemiology, instructions" = "https://jeaweb.jp/journal/authors/instruction.html"))
style("cochrane", "Cochrane Reviews", .g, "systematic reviews, meta-analysis", NULL,
  list(head = list(align = "left"), values = "left", title_mark = TRUE, order = c("marks", "abbr"), abbr = "", eq = ": ", blank = "\u2014"),
  c(Title = "Sentence case without a full stop.", Headings = "Bold, at the left, in sentence case.", Alignment = "Cells at the left and top.", Footnotes = "Raised lowercase letters. A note on the whole table has its mark at the end of the title.", Intervals = "An en dash or the word to.", `Empty cells` = "A dash or NA, not a blank."),
  c("Cochrane style manual, tables" = "https://www.cochrane.org/authors/handbooks-and-manuals/style-manual/tables-and-figures/tables"))

.g <- "Infectious disease and surveillance"
style("mmwr", "MMWR", .g, "Morbidity and Mortality Weekly Report, CDC", NULL,
  list(cap = list(label = "TABLE", tb = TRUE), marks = c("*", DG, SE_, PI_, "**", strrep(DG, 2), strrep(SE_, 2), strrep(PI_, 2)), title_mark = TRUE, star_raised = FALSE, gap = TRUE, order = c("abbr", "marks"), eq = " = ", ci = DASH, blank = "\u2014", count = "No. (%)", pct = FALSE, p = list(head = "p-value")),
  c(Footnotes = "* \u2020 \u00a7 \u00b6 and doubles, starting at the title, then left to right. All raised but the asterisk.", Intervals = "In brackets with an en dash, in the same cell as the percentage.", `Empty cells` = "An em dash, never a blank."),
  c("MMWR author guide" = "https://www.cdc.gov/mmwr/author_guide.html"))
style("eid", "Emerging Infectious Diseases", .g, "EID, CDC", NULL,
  list(marks = c("*", DG, DD, SE_, PI_, "#", "**", strrep(DG, 2)), title_mark = TRUE, raised = FALSE, order = c("marks", "abbr"), rules = list(top = 0.75, bottom = 0.75), size = 8, count = "no. (%)", pct = FALSE, abbr = "", eq = ", ", blank = "NA", ci = DASH, p = list(head = "p value")),
  c(Title = "Sentence case without a full stop, above the table.", Lines = "Under the headings. None between columns.", Headings = "Sentence case.", Footnotes = "* \u2020 \u2021 \u00a7 \u00b6 # and doubles, no space before the text, each ending with a full stop.", Numbers = "Counts as no. (%).", `Empty cells` = "NA or ND.", Font = "Arial, 8 point."),
  c("EID, tables" = "https://wwwnc.cdc.gov/eid/pages/tables.htm"))
style("eurosurveillance", "Eurosurveillance", .g, "Euro Surveill, ECDC", NULL,
  list(cap = list(tb = TRUE), abbr = "", eq = ": ", ci = DASH, p = list(head = "p value"), order = c("abbr", "marks", "general"), count = ""),
  c(Title = "Names the disease, the grouping, town, country, dates and (n = number).", Footnotes = "Abbreviations in alphabetical order, then letters, then other notes and the source.", Numbers = "Numbers and percentages in separate columns. The Table 1 method keeps them together, so split those yourself."),
  c("Eurosurveillance, for authors" = "https://www.eurosurveillance.org/for-authors"))
style("ccdr", "Canada Communicable Disease Report", .g, "CCDR, Public Health Agency of Canada", NULL,
  list(cap = list(after = ":", tb = TRUE), values = "right", abbr = "Abbreviations: ", p = list(i = TRUE, form = "three"), ci = DASH, blank = "\u2014", order = c("abbr", "marks", "general")),
  c(Title = "Bold, with a colon after the number, in sentence case without a full stop.", Alignment = "Numbers at the right, the rest at the left.", Footnotes = "Abbreviations, then raised letters, then notes and the source.", Numbers = "Commas in numbers above 1,000.", `P values` = "Italic P, down to P<0.001.", Intervals = "An en dash, as in 1.76\u20133.42.", `Empty cells` = "A dash, never a blank."),
  c("CCDR, information for authors" = "https://www.canada.ca/en/public-health/services/reports-publications/canada-communicable-disease-report-ccdr/submit-a-manuscript-information-authors.html"))
style("paho", "Pan American Journal of Public Health", .g, "PAHO, RPSP, Revista Panamericana de Salud Publica", NULL,
  list(abbr = "", eq = ", ", blank = "\u2026", thou = THIN),
  c(Title = "Gives the place, date and source.", Lines = "Exactly three, all horizontal.", Footnotes = "Raised lowercase letters, top to bottom and left to right.", Numbers = "Digits in threes with a space.", `Empty cells` = "An ellipsis for missing, NA for not applicable, with a footnote."),
  c("Instructions for authors" = "https://journal.paho.org/en/instructions-authors"))
style("jid", "Journal of Infectious Diseases", .g, "JID, IDSA, Oxford University Press", NULL,
  list(ci = DASH, p = list(i = TRUE, zero = FALSE)),
  c(Lines = "None between columns. No colour or shading.", Headings = "Every column has one, with its unit in brackets.", Footnotes = "Raised lowercase letters, read across. Abbreviations are explained."),
  c("JID, author guidelines" = "https://academic.oup.com/jid/pages/author-guidelines"))
style("trstmh", "Transactions of the Royal Society of Tropical Medicine and Hygiene", .g, "TRSTMH, International Health", NULL,
  list(p = list(head = "p-Value"), blank = "ND", abbr = "", eq = ", ", ci = DASH, thou = THIN, thou_from = 10000),
  c(Lines = "No shading.", Headings = "Units in brackets at the top of the column.", Footnotes = "Raised lowercase letters.", Numbers = "A space between thousands from 10 000. A zero before the point.", `P values` = "Lowercase p, two decimals, down to p<0.001.", `Empty cells` = "ND or NA, not a blank."),
  c("Transactions, general instructions" = "https://academic.oup.com/trstmh/pages/General_Instructions"))
style("epidinfect", "Epidemiology and Infection", .g, "Cambridge University Press", NULL,
  list(thou = "", abbr = "", eq = ", ", ci = DASH),
  c(Title = "Short.", Lines = "None inside the table.", Headings = "Short.", Footnotes = "Explain what the headings leave out.", Numbers = "No commas between thousands."),
  c("Preparing your materials" = "https://www.cambridge.org/core/journals/epidemiology-and-infection/information/author-instructions/preparing-your-materials"))

.g <- "Science journals"
style("nature", "Nature", .g, "Nature Medicine, Nature Communications, Scientific Reports", "nature",
  list(cap = list(after = " |", tb = TRUE), order = c("general", "abbr", "marks"), oneline = TRUE, abbr = "", eq = ", ", ci = DASH, p = list(i = TRUE)),
  c(Title = "One line, bold.", Footnotes = "Signs and abbreviations are explained straight below the table.", Intervals = "~An en dash, as in 1.40 (1.23\u20131.59)."),
  c("Nature, guide to authors" = "https://www.nature.com/nature/authors/gta"))
style("science", "Science", .g, "AAAS, Science Advances, Science Translational Medicine", NULL,
  list(cap = list(tb = TRUE, stop = TRUE), marks = c("*", DG, DD, SE_, PI_, "#", "**"), font = "Times New Roman", size = 10, order = c("general", "abbr", "marks"), oneline = TRUE, abbr = "", eq = ", ", p = list(i = TRUE)),
  c(Title = "The number, then a short sentence that names the contents.", Headings = "Every column has one, with its unit in brackets.", Footnotes = "* \u2020 \u2021 \u00a7 \u00b6 # **.", Font = "Times New Roman, single spaced."),
  c("Science, preparing a manuscript" = "https://www.science.org/content/page/instructions-preparing-initial-manuscript"))
style("pnas", "PNAS", .g, "Proceedings of the National Academy of Sciences", NULL,
  list(marks = twice(c("*", DG, DD, SE_, PI_, "#")), head = list(b = FALSE), abbr = "", eq = ", ", p = list(i = TRUE), ci = DASH),
  c(Title = "Short, above the table.", Footnotes = "Below the table. The signs follow the order PNAS gives for footnotes in the text."),
  c("PNAS, submitting your manuscript" = "https://www.pnas.org/author-center/submitting-your-manuscript"))
STYLES$pnas$marks <- append(STYLES$pnas$marks, "||", 6)
style("plos", "PLOS journals", .g, "PLOS ONE, PLOS Medicine, PLOS Global Public Health, PLOS Neglected Tropical Diseases", "plos",
  list(cap = list(tb = TRUE, stop = TRUE), rules = list(top = 0.5, head = 0.5, bottom = 0.5, grid = TRUE), p = list(head = "p-value", form = "three"), values = "left", abbr = "", eq = ", "),
  c(Title = "Above the table. The legend and notes go below.", Lines = "A grid of real cells, all text in black.", Headings = "A bold first row.", Numbers = "Percentages with their numerator and denominator.", `P values` = "Exact from 0.001, otherwise p < 0.001."),
  c("PLOS ONE, tables" = "https://journals.plos.org/plosone/s/tables", "PLOS ONE, submission guidelines" = "https://journals.plos.org/plosone/s/submission-guidelines"))

.g <- "Publishers"
style("elsevier", "Elsevier journals", .g, "Global Epidemiology, Annals of Epidemiology, Journal of Clinical Epidemiology, Preventive Medicine, Vaccine", "elsevier-vancouver",
  list(cap = list(line = TRUE, after = ""), head = list(b = FALSE), abbr = "", eq = ", "),
  c(Lines = "None between columns, and no shading.", Footnotes = "Below the table."),
  c("Global Epidemiology, guide for authors" = "https://www.elsevier.com/journals/global-epidemiology/2590-1133/guide-for-authors"))
style("springer", "Springer and BMC journals", .g, "BioMed Central, European Journal of Epidemiology, BMC Public Health, BMC Medical Research Methodology, BMC Infectious Diseases", "biomed-central",
  list(cap = list(after = ""), abbr = "", eq = " ", ci = DASH, order = c("general", "abbr", "marks")),
  c(Title = "A caption that explains the parts of the table.", Footnotes = "Raised lowercase letters below the table. Asterisks for significance."),
  c("A Springer journal, submission guidelines" = "https://link.springer.com/journal/44190/submission-guidelines", "A BMC journal, preparing a manuscript" = "https://jasbsci.biomedcentral.com/submission-guidelines/preparing-your-manuscript/research"))
style("wiley", "Wiley journals (AMA)", .g, "Statistics in Medicine, Tropical Medicine and International Health", NULL,
  list(cap = list(label = "TABLE", after = ""), values = "decimal", note = "Note.", order = c("general", "abbr", "marks"), p = list(i = TRUE, zero = FALSE), blank = "\u2026", thou = THIN, thou_from = 10000, ci = DASH, count = "No. (%)", pct = FALSE),
  c(Title = "TABLE and the number in bold, then a sentence case title without a full stop.", Headings = "Bold, on the bottom line.", Alignment = "Numbers line up on the point.", Footnotes = "Note., then abbreviations, then raised letters, then asterisks. Each ends with a full stop.",
    Numbers = "A space between thousands.", `P values` = "Capital italic P without the zero before the point.", `Empty cells` = "An ellipsis."),
  c("Wiley AMA style manual, section 2.19" = "https://authors.wiley.com/asset/Wiley-AMA-Style-Manual.pdf"))
style("tandf", "Taylor and Francis journals", .g, "Routledge, Global Health Action, Infectious Diseases", NULL,
  list(values = "decimal", abbr = "", eq = ", ", ci = DASH, rules = list(top = 0.75, bottom = 0.75)),
  c(Lines = "Only at the head and foot. No shading or colour.", Footnotes = "Raised lowercase letters, from the top left to the bottom right.", Numbers = "The same decimals all the way down a column."),
  c("Including tables in your article" = "https://authorservices.taylorandfrancis.com/publishing-your-research/writing-your-paper/including-tables-in-your-article/"))
style("frontiers", "Frontiers journals", .g, "Frontiers in Public Health, Frontiers in Medicine", "frontiers",
  list(head = list(align = "left"), values = "left", abbr = "", eq = ", ", order = c("general", "abbr", "marks")),
  c(Title = "Above the table, as one paragraph."),
  c("Frontiers, author guidelines" = "https://www.frontiersin.org/guidelines/author-guidelines"))
style("mdpi", "MDPI journals", .g, "IJERPH, Vaccines, Epidemiologia, Tropical Medicine and Infectious Disease", NULL,
  list(cap = list(stop = TRUE), font = "Palatino Linotype", oneline = TRUE, order = c("general", "abbr", "marks"), abbr = "", eq = ": ", blank = "-", thou_from = 10000, ci = DASH, p = list(head = "p-Value")),
  c(Title = "Above the table.", Lines = "None between columns, and no blank rows.", Footnotes = "One paragraph.", Numbers = "A zero before the point, and commas from five digits.", Intervals = "An en dash for ranges.", `Empty cells` = "A hyphen."),
  c("MDPI layout style guide" = "https://www.mdpi.com/authors/layout"))
style("jmir", "JMIR journals", .g, "Journal of Medical Internet Research, JMIR Public Health and Surveillance", NULL,
  list(groups = TRUE, head = list(align = "left"), values = "left", abbr = "", eq = ": ", ci = HYPHEN, thou_from = 10000, p = list(i = TRUE, zero = FALSE), pct = FALSE),
  c(Headings = "Category headings in bold, units after a comma.", Footnotes = "Raised lowercase letters. Asterisks are discouraged.", Numbers = "Commas from 10,000. Counts as n (%).", `P values` = "Exact, two decimals, without the zero before the point, down to P<.001.", Intervals = "A hyphen, as in 2.2-4.8, or the word to where a limit is negative."),
  c("JMIR, tables" = "https://support.jmir.org/hc/en-us/articles/115004167607", "JMIR, statistics" = "https://support.jmir.org/hc/en-us/articles/360019690851"))
rm(.g)
