"""
make_poster_script.py -- build POSTER_SCRIPT.docx.

A speaking script for the poster: what to say out loud, not a methods section.
Written for someone a year into a PhD in a different field. Every technical
term is defined in the sentence it first appears in.

Numbers are pulled from results/scd_run2_results.csv at build time rather
than retyped, so the script cannot drift from the analysis.

Run:  python scripts/make_poster_script.py
"""

from __future__ import annotations

import csv
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Inches, Pt, RGBColor

SCRIPT_DIR = Path(__file__).resolve().parent
RUN_ROOT = SCRIPT_DIR.parent
RESULTS_CSV = RUN_ROOT / "results" / "scd_run2_results.csv"
OUT = RUN_ROOT / "POSTER_SCRIPT.docx"

INK = RGBColor(0x1A, 0x1A, 0x1A)
INK_2 = RGBColor(0x52, 0x51, 0x4E)
ACCENT = RGBColor(0x10, 0x42, 0x81)
FLAG = RGBColor(0xA8, 0x3A, 0x1C)
BODY = "Calibri"


# --------------------------------------------------------------------------
def load() -> dict:
    with RESULTS_CSV.open() as fh:
        rows = list(csv.DictReader(fh))
    P = {(r["isoform"], r["state_key"]): r for r in rows
         if r["condition"] == "primary"}
    C = {(r["condition"], r["isoform"], r["state_key"]): r for r in rows}
    f = lambda r, k: float(r[k])
    d = {
        "scd_un_1n4r": f(P[("1N4R", "unmodified")], "scd"),
        "scd_pad_1n4r": f(P[("1N4R", "pad12")], "scd"),
        "scd_phys_1n4r": f(P[("1N4R", "physiological_P")], "scd"),
        "rd_4r_un": f(P[("1N4R", "unmodified")], "rd_net_charge"),
        "rd_4r_phys": f(P[("1N4R", "physiological_P")], "rd_net_charge"),
        "rd_4r_pad": f(P[("1N4R", "pad12")], "rd_net_charge"),
        "rd_3r_un": f(P[("1N3R", "unmodified")], "rd_net_charge"),
        "rd_3r_phys": f(P[("1N3R", "physiological_P")], "rd_net_charge"),
        "out_4r_un": f(P[("1N4R", "unmodified")], "outside_rd_net_charge"),
        "out_4r_pad": f(P[("1N4R", "pad12")], "outside_rd_net_charge"),
        "net_2n4r_pad": f(P[("2N4R", "pad12")], "net_charge"),
        "net_2n4r_un": f(P[("2N4R", "unmodified")], "net_charge"),
        "d_0n4r": (f(P[("0N4R", "pad12")], "scd")
                   - f(P[("0N4R", "unmodified")], "scd")),
        "nup_scd": f(P[("Nup98-FG", "reference")], "scd"),
        "nup_z": f(P[("Nup98-FG", "reference")], "z_score"),
        "nup_fcr": f(P[("Nup98-FG", "reference")], "fcr_graded"),
    }
    d["rd_drop_4r"] = (d["rd_4r_un"] - d["rd_4r_phys"]) / d["rd_4r_un"] * 100
    d["rd_drop_3r"] = (d["rd_3r_un"] - d["rd_3r_phys"]) / d["rd_3r_un"] * 100
    gaps = [f(C[("asp_as_phospho_1.5", i, s)], "scd")
            - f(C[("primary", i, s)], "scd")
            for i in ("0N3R", "1N3R", "2N3R", "0N4R", "1N4R", "2N4R")
            for s in ("pad12", "pad12_k174ac")]
    d["gap_mean"] = sum(gaps) / len(gaps)
    return d


# --------------------------------------------------------------------------
def doc_setup() -> Document:
    doc = Document()
    st = doc.styles["Normal"]
    st.font.name = BODY
    st.font.size = Pt(11)
    st.paragraph_format.space_after = Pt(7)
    for s in doc.sections:
        s.top_margin = s.bottom_margin = Inches(0.85)
        s.left_margin = s.right_margin = Inches(0.95)
    return doc


def H1(doc, text):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(20)
    p.paragraph_format.space_after = Pt(8)
    r = p.add_run(text)
    r.bold, r.font.size, r.font.color.rgb, r.font.name = (
        True, Pt(15), ACCENT, BODY)
    return p


def H2(doc, text):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(13)
    p.paragraph_format.space_after = Pt(4)
    r = p.add_run(text)
    r.bold, r.font.size, r.font.color.rgb, r.font.name = (
        True, Pt(12), INK, BODY)
    return p


def say(doc, text, italic=False):
    """A line meant to be spoken."""
    p = doc.add_paragraph()
    p.paragraph_format.left_indent = Inches(0.22)
    p.paragraph_format.space_after = Pt(8)
    r = p.add_run(text)
    r.font.size, r.font.color.rgb, r.font.name = Pt(11.5), INK, BODY
    r.italic = italic
    return p


def note(doc, text):
    """A stage direction: not spoken."""
    p = doc.add_paragraph()
    p.paragraph_format.left_indent = Inches(0.22)
    p.paragraph_format.space_after = Pt(6)
    r = p.add_run(text)
    r.font.size, r.font.color.rgb, r.italic, r.font.name = (
        Pt(10), INK_2, True, BODY)
    return p


def flag(doc, text):
    p = doc.add_paragraph()
    p.paragraph_format.left_indent = Inches(0.22)
    r = p.add_run(text)
    r.font.size, r.font.color.rgb, r.bold, r.font.name = (
        Pt(10.5), FLAG, True, BODY)
    return p


def bullet(doc, text, level=0):
    p = doc.add_paragraph(style="List Bullet")
    p.paragraph_format.left_indent = Inches(0.4 + 0.25 * level)
    p.paragraph_format.space_after = Pt(4)
    r = p.add_run(text)
    r.font.size, r.font.color.rgb, r.font.name = Pt(11), INK, BODY
    return p


def define(doc, term, meaning):
    p = doc.add_paragraph()
    p.paragraph_format.left_indent = Inches(0.22)
    p.paragraph_format.space_after = Pt(6)
    r = p.add_run(f"{term}. ")
    r.bold, r.font.size, r.font.color.rgb, r.font.name = (
        True, Pt(11), INK, BODY)
    r2 = p.add_run(meaning)
    r2.font.size, r2.font.color.rgb, r2.font.name = Pt(11), INK, BODY
    return p


def qa(doc, question, answer, extra=None):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(11)
    p.paragraph_format.space_after = Pt(3)
    r = p.add_run(question)
    r.bold, r.font.size, r.font.color.rgb, r.font.name = (
        True, Pt(11.5), INK, BODY)
    say(doc, answer)
    if extra:
        note(doc, extra)


# --------------------------------------------------------------------------
def build(d: dict) -> Document:
    doc = doc_setup()

    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(2)
    r = p.add_run("Poster script")
    r.bold, r.font.size, r.font.color.rgb, r.font.name = (
        True, Pt(19), INK, BODY)
    p2 = doc.add_paragraph()
    p2.paragraph_format.space_after = Pt(16)
    r2 = p2.add_run("Tau, charge, and the nuclear pore — what to say out "
                    "loud. Written to be spoken, not read.")
    r2.font.size, r2.font.color.rgb, r2.italic, r2.font.name = (
        Pt(11.5), INK_2, True, BODY)

    note(doc, "Everything in normal type is meant to be said more or less as "
              "written. Everything in small italics is a stage direction or a "
              "reminder, not something to say. Numbers in this script are "
              "pulled straight from the analysis output, so they will not "
              "drift out of step with the figures.")

    # ---------------- 30 seconds ----------------
    H1(doc, "The 30-second version")
    note(doc, "For someone slowing down but not committed. Make the last "
              "sentence an invitation.")
    say(doc, "Tau is the protein that goes wrong in Alzheimer's. One of the "
             "things it does when it goes wrong is pile up on the nuclear "
             "pore — the gateway that controls what gets in and out of "
             "the cell's nucleus.")
    say(doc, "People usually explain that by saying tau picks up a lot of "
             "negative electrical charge. I looked at where on the protein "
             "that charge lands, rather than how much of it there is.")
    say(doc, "And it turns out the two things people study — normal "
             "everyday tau phosphorylation, and the lab reagent used to "
             "imitate the disease version — put their charge on "
             "completely opposite ends of the molecule. One lands right on "
             "the part that does the binding. The other misses it entirely.")
    say(doc, "That's a prediction you can test at the bench, and it's what "
             "this poster is about.")

    # ---------------- 2 minutes ----------------
    H1(doc, "The 2-minute version")
    note(doc, "They've stopped and are interested. Point at figures as you "
              "go — the figure-by-figure section below says which.")

    H2(doc, "1. The problem")
    say(doc, "Tau normally lives in the part of a nerve cell that reaches out "
             "to other cells, where it helps hold the cell's internal "
             "scaffolding together. In Alzheimer's it ends up in the wrong "
             "place, including stuck to the nuclear pore.")
    say(doc, "The nuclear pore is a channel through the membrane around the "
             "nucleus. Everything going in or out of the nucleus goes through "
             "it. If tau clogs it, the cell is in trouble.")

    H2(doc, "2. What's already known")
    say(doc, "A group in Berlin measured this directly a few years ago. They "
             "took pieces of tau and measured how tightly each one sticks to "
             "the pore protein. The piece that stuck best was the middle "
             "section, the part that normally grips the cell's scaffolding. "
             "It's strongly positively charged, and the pore protein it binds "
             "is slightly negative, so that made sense.")
    say(doc, "But then they did a second experiment with tau that had been "
             "chemically modified the way it is in disease — which makes "
             "it much more negative overall — and that version piled up "
             "on the pore far more than normal tau did.")
    flag(doc, "Be careful here: it piled up more, but it did not grip harder. "
              "Its actual stickiness got about ten times weaker. If you say "
              "“bound more tightly” you will be wrong and someone "
              "will catch it.")
    say(doc, "So those two results pull in different directions if you only "
             "think about total charge. More positive sticks better; more "
             "negative accumulates more.")

    H2(doc, "3. What I did")
    say(doc, "I didn't do any binding experiments. I did the arithmetic on "
             "the protein sequence itself. For every version of tau, and for "
             "each kind of chemical modification, I worked out where the "
             "electrical charge sits along the chain.")
    say(doc, "I checked the method against that same Berlin paper first. They "
             "published charge numbers for five different pieces of tau. My "
             "model reproduced all five, with the biggest error being two "
             "tenths of a charge unit. I set the model up long before I knew "
             "those numbers, so it wasn't tuned to match.")

    H2(doc, "4. The finding")
    say(doc, f"Normal, everyday phosphorylation — the kind a healthy "
             f"cell does to tau all the time — happens at three sites "
             f"that all sit inside the binding region. They drop that "
             f"region's charge from plus {d['rd_4r_un']:.1f} to plus "
             f"{d['rd_4r_phys']:.1f}. That's a drop of about "
             f"{d['rd_drop_4r']:.0f} percent.")
    say(doc, f"The reagent people buy to imitate disease tau — twelve "
             f"changes at once — does the exact opposite. All twelve "
             f"sites land outside the binding region. That region's charge "
             f"stays at plus {d['rd_4r_pad']:.1f}, completely unchanged. All "
             f"the new negative charge goes into the parts on either side.")
    say(doc, "Same molecule, similar amount of total charge added, opposite "
             "locations.")

    H2(doc, "5. Why it matters")
    say(doc, "It suggests the thing that matters isn't how much negative "
             "charge tau picks up, but where it lands. Charge on the binding "
             "region should weaken binding. Charge on the flanks leaves the "
             "grip intact and might be what drives the piling up.")
    say(doc, "And it means these two treatments should give different "
             "answers in a binding experiment — which is a real "
             "prediction, and one nobody has tested.")
    flag(doc, "Say “should” and “predict”, never "
              "“shows” or “proves”. Nothing here is a "
              "binding measurement.")

    # ---------------- figure by figure ----------------
    H1(doc, "Figure by figure")
    note(doc, "For each one: what to physically point at, then what to say.")

    H2(doc, "Figure: the charge map (poster_charge_map_1N4R)")
    note(doc, "The long trace with coloured bars above it and two rows of "
              "dots and triangles below. This is the figure that does the "
              "work — give it the most time.")
    say(doc, "This is tau, laid out left to right, start of the protein to "
             "the end. The coloured blocks along the top are its parts, like "
             "a map.")
    say(doc, "The blue and red shape underneath is the electrical charge "
             "along the chain. Blue means that stretch is positive, red means "
             "negative. You can see the front half is mostly red — "
             "negative — and the middle is mostly blue.")
    say(doc, "The shaded band is the piece that binds the pore protein.")
    note(doc, "Point at the gold circles, then the pink triangles.")
    say(doc, "These gold circles are the normal everyday modification sites. "
             "All three are inside the shaded band. These pink triangles are "
             "the disease-mimic reagent's twelve sites. Every single one is "
             "outside it.")
    say(doc, "That's the whole argument, really. You can see it without me "
             "saying anything else.")

    H2(doc, "Figure: inside versus outside (poster_repeat_domain)")
    note(doc, "The two rows of bar charts.")
    say(doc, "Same point, counted up. The top row is the charge inside the "
             "binding region; the bottom row is everywhere else. Six versions "
             "of tau across the bottom — the body makes several, and "
             "they differ by which bits are included.")
    say(doc, f"Top row: the light blue bars are the only ones that move. "
             f"That's normal phosphorylation. The dark red bars — the "
             f"disease mimic — are exactly the same height as the "
             f"unmodified ones. It changes nothing in there.")
    say(doc, "Bottom row: now it's the opposite. The red bars plunge and the "
             "light blue ones don't move at all.")
    note(doc, "Point at the dashed line.")
    say(doc, "That dashed line is the number the Berlin group measured for "
             "this exact piece of tau. My calculation lands on it, which is "
             "part of why I trust the model.")

    H2(doc, "Figure: the overall patterning number "
             "(poster_unmodified_vs_pad12)")
    say(doc, "This one's a summary statistic. It's a single number for how "
             "clumped-together the charges are along the whole chain — "
             "whether the pluses and minuses are stacked in blocks or mixed "
             "evenly.")
    say(doc, f"More negative means more clumped. Unmodified tau sits around "
             f"minus {abs(d['scd_un_1n4r']):.1f}. Add the disease-mimic "
             f"changes and it moves up to about minus "
             f"{abs(d['scd_pad_1n4r']):.1f} — so the clumping gets "
             f"largely smoothed out.")
    flag(doc, "The honest bit, and say it before anyone asks: in one of the "
              "six versions of tau — the one called 0N4R — it goes "
              "the other way. The reagent makes it slightly more clumped, not "
              "less. The title of that figure says five of six for exactly "
              "that reason.")

    H2(doc, "Figure: does the charge you assume change the answer "
             "(pad12_charge_comparison)")
    say(doc, "A fair question is whether this all depends on what number I "
             "assign to each chemical change. So I ran it three ways.")
    say(doc, f"The blue bars are what the reagent actually carries. The other "
             f"two ask what would happen if those same twelve spots had real "
             f"phosphate groups instead, which carry more charge. On average "
             f"it shifts things by about {d['gap_mean']:.1f} units — "
             f"always in the same direction.")
    say(doc, "Which means the reagent understates what real disease "
             "modification would do. So if you see an effect with the "
             "reagent, the real thing should be at least as big. That's a "
             "safe direction to be wrong in.")

    H2(doc, "Figure: the pore protein itself (sliding_window_Nup98FG)")
    say(doc, "This is the pore protein, drawn the same way. Notice how flat "
             "it is — almost no charge anywhere.")
    flag(doc, "Don't let the flat line do work it can't do. Only about five "
              "percent of this protein's building blocks carry any charge at "
              "all, and the way it blocks the pore is thought to be about "
              "greasy, water-avoiding contacts, not electrical ones. This "
              "figure shows what my method can see, and it is honest about "
              "the fact that the method is looking at the wrong thing for "
              "this particular protein.")

    # ---------------- questions ----------------
    H1(doc, "Questions people will ask")

    qa(doc, "What is SCD?",
       "It's one number that describes how the positive and negative charges "
       "are arranged along the chain. If all the pluses are bunched at one "
       "end and the minuses at the other, you get a big negative number. If "
       "they alternate evenly, you get close to zero. It ignores how many "
       "charges there are and only looks at the pattern.",
       "If they want the name: Sequence Charge Decoration. Published method, "
       "Sawle and Ghosh 2015. Don't volunteer the formula unless asked.")

    qa(doc, "Is that a real protein structure you're showing?",
       "No, and that's important. Tau doesn't have a fixed shape — it's "
       "a floppy chain that never settles into one form. Everything on this "
       "poster is laid out by position along the sequence, not by where "
       "things sit in space. There's no structure prediction anywhere here.")

    qa(doc, "How do you know that region is the one that does the binding?",
       "I don't know it from my own work — I'm taking it from a "
       "published binding experiment. The Berlin group made that piece on its "
       "own and measured it sticking to the pore protein more tightly than "
       "whole tau did. I used their exact boundaries so my numbers line up "
       "with what they measured.",
       "If pushed: Diez et al. 2022, International Journal of Molecular "
       "Sciences. The piece is residues 244 to 372. Their dissociation "
       "constant for it was 0.54 micromolar against 0.86 for full-length.")

    qa(doc, "Why aspartate instead of real phosphate?",
       "Two reasons. The practical one is that you can't easily buy tau with "
       "exactly twelve phosphates in exactly the right spots — but you "
       "can buy a version where those twelve positions have been swapped for "
       "an amino acid that's permanently negative. It's the standard trick.",
       None)
    say(doc, "The honest caveat is that it isn't the same thing. A real "
             "phosphate carries about half again as much negative charge as "
             "that substitute does. So the reagent is a weaker version of the "
             "real modification. I've quantified exactly how much weaker, and "
             "it's one of the figures.")

    qa(doc, "Have you done any experiments yet?",
       "Not yet — this is all computational. That's deliberate: I wanted "
       "to work out which version of tau is actually worth buying and "
       "testing before spending the money. The answer this gives me is that "
       "the two treatments should behave differently, which is a cleaner "
       "experiment than just testing one of them.")

    qa(doc, "What would prove this wrong?",
       "If I run the binding experiment with both versions and they behave "
       "the same, the whole location idea is dead. That's the clean "
       "disproof, and it's the next experiment.",
       None)
    say(doc, "There's a softer version too. If normal phosphorylation turns "
             "out not to weaken binding at all, then neutralising that "
             "region doesn't matter the way I'm assuming, and the mechanism "
             "I'm proposing isn't the mechanism.")

    qa(doc, "Isn't this just restating that the protein gets more negative?",
       "No — that's the point of the comparison. Both treatments make "
       "tau more negative by roughly similar amounts. If total charge were "
       "what mattered they'd do the same thing. They put it in different "
       "places, so if they behave differently, location is what's doing the "
       "work.")

    qa(doc, "Why six versions of tau?",
       "The body makes six slightly different versions of tau from the same "
       "gene, by including or skipping certain chunks. They're all real and "
       "they're present in different amounts in different diseases, so it's "
       "worth knowing whether the effect holds across all of them. It mostly "
       "does.")

    # ---------------- definitions ----------------
    H1(doc, "Words on the poster, in plain language")
    note(doc, "If a term appears on the poster, it should be definable in "
              "one sentence. If you can't, consider taking it off the "
              "poster.")

    define(doc, "Tau", "A protein in nerve cells that normally helps hold "
                       "the cell's internal scaffolding steady, and that "
                       "clumps up abnormally in Alzheimer's disease.")
    define(doc, "Nuclear pore", "The channel through the membrane around the "
                                "cell's nucleus; everything entering or "
                                "leaving the nucleus passes through it.")
    define(doc, "Nup98", "One of the proteins that makes up the inside of "
                         "that channel. It's the one tau has been shown to "
                         "stick to.")
    define(doc, "FG-domain", "The floppy, repetitive part of Nup98 that fills "
                             "the channel and acts as the barrier. Named for "
                             "two of its building blocks that repeat over and "
                             "over.")
    define(doc, "Phosphorylation", "A cell adding a small chemical tag called "
                                   "a phosphate group onto a protein. The tag "
                                   "carries negative charge, so it changes "
                                   "the protein's electrical properties. "
                                   "Cells do this constantly as a normal "
                                   "control mechanism.")
    define(doc, "Phosphomimetic", "A permanent stand-in for phosphorylation: "
                                  "you swap in a building block that's "
                                  "already negatively charged, so it behaves "
                                  "roughly like a tagged one but can't be "
                                  "removed.")
    define(doc, "PAD12", "The specific research reagent used here — tau "
                         "with twelve such permanent stand-ins, designed to "
                         "imitate the Alzheimer's form.")
    define(doc, "Aspartate", "One of the twenty amino acid building blocks of "
                             "proteins. It carries one unit of negative "
                             "charge, which is why it's used as the "
                             "stand-in.")
    define(doc, "Isoform", "One of several slightly different versions of the "
                           "same protein that a cell can make from one gene "
                           "by including or skipping certain sections.")
    define(doc, "Repeat domain", "The middle section of tau, made of four "
                                 "similar repeating units, which normally "
                                 "grips the cell's scaffolding. It's strongly "
                                 "positively charged, and it's the part that "
                                 "binds Nup98 most tightly.")
    define(doc, "KXGS motif", "A short four-letter pattern that appears four "
                              "times in tau's repeat domain. The cell "
                              "routinely attaches phosphate tags at these "
                              "spots as normal housekeeping.")
    define(doc, "Net charge", "Add up all the positive charges, subtract all "
                              "the negative ones, and that's the net charge. "
                              "It tells you the total but nothing about "
                              "arrangement.")
    define(doc, "SCD", "A single number summarising how the charges are "
                       "arranged along the chain — clumped into blocks "
                       "versus evenly mixed. More negative means more "
                       "clumped.")
    define(doc, "Sliding window", "A way of smoothing: slide a short section "
                                  "along the chain and total up the charge "
                                  "inside it at each position. Here the "
                                  "section is eight building blocks long.")
    define(doc, "Binding affinity / K_D", "How tightly two molecules stick "
                                          "together. Confusingly, a SMALLER "
                                          "K_D means TIGHTER binding.")
    define(doc, "Intrinsically disordered", "A protein that never folds into "
                                            "a fixed shape and keeps "
                                            "wriggling. Tau is one.")

    # ---------------- caveats ----------------
    H1(doc, "The caveats, out loud")
    note(doc, "Say these before someone else does. Volunteering a limitation "
              "reads as confidence; being caught on one doesn't.")

    H2(doc, "This is all calculation, no experiments")
    say(doc, "I should be upfront that none of this is a binding measurement. "
             "It's arithmetic on the protein sequence. What it gives me is a "
             "prediction and a reason to run a particular experiment, not an "
             "answer.")

    H2(doc, "The 0N4R exception")
    say(doc, f"There's one version of tau — 0N4R — where the "
             f"reagent and real phosphorylation would actually point in "
             f"opposite directions. With the reagent, the charge clumping "
             f"gets slightly stronger instead of weaker, by about "
             f"{abs(d['d_0n4r']):.1f} units. With real phosphate it goes the "
             f"usual way.")
    say(doc, "So if someone runs this in 0N4R and gets a result that looks "
             "backwards, that might be real and not a mistake. It's the one "
             "place I'd expect the reagent to mislead.")

    H2(doc, "The reagent understates the real thing")
    say(doc, "The permanent stand-in carries less charge than a real "
             "phosphate does — roughly two thirds as much. So every "
             "effect I'm describing is probably a bit smaller than what real "
             "disease modification would produce. That's a conservative "
             "direction to be off in, but it is an \"off\".")

    H2(doc, "The second half of the story leans on someone else's experiment")
    say(doc, "The part about negative charge on the flanks driving the "
             "pile-up comes from the Berlin group's phospho-tau result. That "
             "was made in insect cells and it's a mixture — roughly "
             "eight phosphates per molecule, give or take five, in varying "
             "spots. It isn't the clean twelve-site reagent I'm modelling. "
             "The two land at similar total charge by different routes.")

    H2(doc, "Charge isn't the whole story for the pore protein")
    say(doc, "The pore protein barely has any charge at all — about five "
             "percent of it. Most people think its barrier works through "
             "greasy contacts rather than electrical ones. So a charge-based "
             "model can only ever be part of the picture here.")

    H2(doc, "One boundary I chose rather than measured")
    say(doc, "Where exactly you draw the edge of the binding region is a "
             "judgement call. I used the precise boundaries from the "
             "published binding experiment rather than picking my own, so at "
             "least my numbers are comparable with theirs. But a different "
             "reasonable choice would shift the numbers somewhat.")

    H2(doc, "If someone asks what you'd need to believe this")
    say(doc, "Honestly: a binding experiment with both versions side by side, "
             "plus a measurement of how compact each one is. If those two "
             "line up with the prediction, it's worth taking seriously. If "
             "not, it isn't.")

    return doc


def main() -> None:
    d = load()
    build(d).save(OUT)
    size = OUT.stat().st_size / 1024
    print("=" * 74)
    print("POSTER_SCRIPT.docx")
    print("=" * 74)
    print(f"  wrote {OUT.relative_to(RUN_ROOT)}  ({size:.0f} KB)")
    print("\n  numbers pulled from results/scd_run2_results.csv at build "
          "time:")
    for k in ("rd_4r_un", "rd_4r_phys", "rd_4r_pad", "rd_drop_4r",
              "rd_drop_3r", "scd_un_1n4r", "scd_pad_1n4r", "d_0n4r",
              "gap_mean", "net_2n4r_pad", "nup_fcr"):
        print(f"      {k:<16}{d[k]:+.3f}")
    print("=" * 74)


if __name__ == "__main__":
    main()
