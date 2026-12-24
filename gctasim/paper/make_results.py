"""Builds the paper's figures and tables from the run folders, so no number is typed by hand.
Usage: python make_results.py   (writes generated/)"""
import glob, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "generated"); os.makedirs(OUT, exist_ok=True)
latest = lambda tag: sorted(glob.glob(os.path.join(HERE, "..", "runs", f"*-{tag}")))[-1]
read = lambda tag, name: pd.read_csv(os.path.join(latest(tag), name + ".csv"))
GREY, BLUE, ORANGE, AQUA, YELLOW, VIOLET, INK = "#8a8a8a", "#257de0", "#f47230", "#00b894", "#f2a600", "#6a4ce2", "#444444"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#999999",
                     "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "pdf.fonttype": 42})


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(OUT, name + ".png"), bbox_inches="tight", dpi=110)
    plt.close(fig)


def table(name, head, rows, spec):
    esc = lambda x: str(x).replace("%", r"\%")
    body = "\n".join(r"\midrule" if r is None else " & ".join(map(esc, r)) + r" \\" for r in rows)
    with open(os.path.join(OUT, name + ".tex"), "w") as f:
        f.write(f"\\begin{{tabular}}{{{spec}}}\n\\toprule\n{head} \\\\\n\\midrule\n{body}\n\\bottomrule\n\\end{{tabular}}\n")


pm = lambda g, e: f"${g:+.1f} \\pm {e:.1f}$"
num = lambda x, k=1: "--" if pd.isna(x) else f"{x:.{k}f}"

# ---- Main comparison
S, G = read("stage5-confirm", "summary").set_index("regime"), read("stage5-confirm", "paired_differences")
gain = lambda r, b: G[(G.regime == r) & (G.versus == b)].iloc[0]
rows = []
for r in S.index:
    x = S.loc[r]
    d = [pm(*gain(r, b)[["gain", "plus_minus"]]) if "GCTA" in r else "--" for b in ("Randomized trials", "Adaptive trials")]
    rows.append([r, num(x.mean36), num(x.early), num(x.late), *d])
table("main", r"Regime & All & Early & Late & vs.\ randomized & vs.\ adaptive", rows, "lrrrrr")
table("efficiency", r"Regime & Per dud & Per harmful & Proven & Treated & Diagnosed & Switches",
      [[r, num(x.patients_per_dud, 0), num(x.patients_per_harmful, 0), num(x.good_found), num(x.treated_to_find, 0),
        num(x.diagnosed_to_find, 0), num(x.switches_per_year)] for r, x in S.iterrows()], "lrrrrrr")

COLOR = {"Usual care": GREY, "Randomized trials": BLUE, "Adaptive trials": VIOLET, "GCTA, equal access": YELLOW,
         "GCTA, monthly": AQUA, "GCTA, full": ORANGE}
fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.1), gridspec_kw=dict(wspace=.72, width_ratios=[1, 1.25]))
for r, c in COLOR.items():
    ax[0].plot([0, 1], S.loc[r, ["early", "late"]], color=c, lw=2, marker="o", ms=6)
    ax[1].plot(S.patients_per_dud[r], S.mean36[r], "o", color=c, ms=8)
ends = sorted((S.late[r], r) for r in COLOR)
y = -9
for v, r in ends:
    y = max(v, y + .36); ax[0].text(1.05, y, r, va="center", color=INK, fontsize=8)
ax[0].set_xticks([0, 1], ["First half of\npatients", "Second half of\npatients"]); ax[0].set_xlim(-.1, 1.1)
ax[0].set_ylabel("Mean months lived (of 36)"); ax[0].set_title("a  Who benefits", loc="left", fontsize=9)
off = {"GCTA, full": (-6, 4, "right"), "GCTA, monthly": (-6, -8, "right"), "Randomized trials": (7, -3, "left"),
       "Adaptive trials": (7, -3, "left"), "GCTA, equal access": (7, -3, "left"), "Usual care": (7, -3, "left")}
for r, (dx, dy, ha) in off.items():
    ax[1].annotate(r, (S.patients_per_dud[r], S.mean36[r]), (dx, dy), textcoords="offset points", ha=ha, fontsize=8, color=INK)
ax[1].set(xlabel="Patients given each drug that is not good", xlim=(-2, 50), ylim=(14, 19.6))
ax[1].set_title("b  Survival against exposure to duds", loc="left", fontsize=9)
save(fig, "main")

# ---- What each part adds
S4, G4 = read("stage4", "summary").set_index("regime"), read("stage4", "paired_differences")
g4 = lambda r: G4[(G4.regime == r) & (G4.versus == "Randomized trials")].iloc[0]
label = {"GCTA, equal access": "GCTA, equal access", "GCTA 2: re-decide monthly": "GCTA, monthly",
         "GCTA 3: + information gain": "\\quad + information gain", "GCTA 4: + randomize close calls": "\\quad\\quad + randomized close calls",
         "GCTA 5: + surprise": "\\quad\\quad\\quad + surprise", "GCTA 6: + circle C": "\\quad\\quad\\quad\\quad + circle C",
         "GCTA 2 + surprise + circle C": "GCTA, monthly + surprise + circle C (full)", "Oracle (all comply)": "Informed benchmark (all comply)"}
table("ladder", r"Regime & Months & vs.\ randomized & Per dud & Proven & Diagnosed",
      [[label.get(r, r), num(x.mean36), pm(*g4(r)[["gain", "plus_minus"]]) if "GCTA" in r else "--",
        num(x.patients_per_dud, 0), num(x.good_found), num(x.diagnosed_to_find, 0)] for r, x in S4.iterrows()], "lrrrrr")

# ---- Overrides
H = read("stage4-hunches", "summary")
fig, ax = plt.subplots(figsize=(4.3, 2.7))
for r, c, l in (("GCTA 2: re-decide monthly", AQUA, "GCTA, monthly"), ("GCTA 4: + randomize close calls", ORANGE, "+ information gain,\nclose calls randomized"),
                ("Randomized trials", BLUE, "Randomized trials")):
    x = H[H.regime == r]; ax.plot(x.hunch, x.mean36, "o-", color=c, lw=2, ms=6)
    ax.text(1.04, x.mean36.iloc[-1] + (.12 if "2:" in r else -.12 if "4:" in r else 0), l, va="center", fontsize=8, color=INK)
ax.set(xlabel="Chance that a doctor acts on a hunch", ylabel="Mean months lived (of 36)", ylim=(14.5, 18), xticks=[0, .5, 1])
save(fig, "overrides")

# ---- Duds
D = read("duds", "summary")
short = {"GCTA, full, single drugs": "GCTA, full", "GCTA, full, single drugs, all comply": "GCTA, full, everyone complies"}
table("duds", r"Regime & Kind & Per drug & Never tried & Per drug tried & By override & No good match yet",
      [[short.get(x.regime, x.regime), x.kind, num(x.patients, 0), f"{100*x.never_tried:.0f}%", num(x.patients_if_tried, 0),
        f"{100*x.share_by_override:.0f}%", f"{100*x.share_no_good_match_yet:.0f}%"] for x in D.itertuples()], "llrrrrr")


# ---- Sweeps
def forest(tag, conds, panels, series, name, h):
    g = read(tag, "paired_differences")
    fig, axes = plt.subplots(1, len(panels), figsize=(7.4, h), sharey=True, sharex=True)
    y = np.arange(len(conds))[::-1]
    for ax, b in zip(axes, panels):
        off = np.linspace(.24, -.24, len(series))
        for (r, (c, l)), dy in zip(series.items(), off):
            x = g[(g.versus == b) & (g.regime == r)].set_index("condition").loc[conds]
            ax.errorbar(x.gain, y + dy, xerr=x.plus_minus, fmt="o", ms=4.5, lw=1.6, color=c, label=l)
        ax.axvline(0, color="#999999", lw=.8); ax.set_title(f"vs. {b[0].lower() + b[1:]}", loc="left", fontsize=9)
        ax.set_xlabel("Months gained")
    axes[0].set_yticks(y, conds)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=len(series), frameon=False, bbox_to_anchor=(.5, 0))
    fig.tight_layout(); save(fig, name)


conds = list(read("stage5-sweep", "mean36").condition)
forest("stage5-sweep", conds, ["Randomized trials", "Adaptive trials"],
       {"GCTA, full, single drugs": (ORANGE, "GCTA, full"), "GCTA, equal access": (YELLOW, "GCTA, equal access")}, "sweep", 4.6)
m = read("stage5-sweep", "mean36").set_index("condition")
table("sweep", "Condition & " + " & ".join(["Usual care", "Randomized", "Adaptive", "GCTA, equal", "GCTA, full"]),
      [[c, *[num(v) for v in m.loc[c]]] for c in conds], "lrrrrr")

# ---- How misleading must scans be?
m = read("stage7", "mean36").set_index("condition")
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.1), sharey=True)
for ax, s in zip(axes, ("20%", "40%")):
    w = ["Honest"] + [f"{s} at {x}%" for x in (25, 50, 75, 100)]
    for r, c, l in (("Usual care", GREY, "Usual care"), ("Trials, progression", BLUE, "Trials, progression"),
                    ("Trials, survival", VIOLET, "Trials, survival"), ("GCTA", ORANGE, "GCTA, full"),
                    ("GCTA + death watch", YELLOW, "+ death watch"), ("GCTA + joint model", AQUA, "+ joint model")):
        ax.plot([0, .25, .5, .75, 1], m.loc[w, r], "o-", color=c, lw=2, ms=5, label=l)
    ax.set(xlabel="Apparent effect of a mirage / effect of a good drug", xticks=[0, .25, .5, .75, 1])
    ax.set_title(f"{s} of not-good drugs are mirages", loc="left", fontsize=9)
axes[0].set_ylabel("Mean months lived (of 36)")
fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=6, frameon=False, bbox_to_anchor=(.5, 0), fontsize=8,
           columnspacing=1.2, handlelength=1.5)
fig.tight_layout(); save(fig, "tipping")
g = read("stage7", "paired_differences")
g = g[g.versus == "Trials, survival"].set_index(["condition", "regime"])
table("tipping", "World & GCTA, full & + death watch & + joint model",
      [[c, *[pm(*g.loc[(c, r)][["gain", "plus_minus"]]) for r in ("GCTA", "GCTA + death watch", "GCTA + joint model")]]
       for c in m.index], "lrrr")

# ---- Platform trials
m = read("stage8", "mean36").set_index("regime")
two = lambda c: c if c == "Honest" else c.split(",")[0].replace(" at ", ", ").replace("%", r"\%")
table("platform", r" & & \multicolumn{2}{c}{Fool everyone} & \multicolumn{4}{c}{Fool carriers only} \\" + "\nRegime & "
      + " & ".join(map(two, m.columns)), [[r, *[num(v) for v in m.loc[r]]] for r in m.index], "l" + "r" * len(m.columns))

# ---- When does seeking information pay?
def info_gains(tag, rules):
    g = read(tag, "paired_differences"); g = g[g.patients == "mean36"].set_index(["condition", "regime"])
    return lambda c: [pm(*g.loc[(c, r)][["gain", "plus_minus"]]) for r in rules]


for name, tag, rules, heads in (
        ("infoexplore", "stage9-explore", ["Equipoise 0.25", "Equipoise 1.0", "Bonus 0.03", "Bonus 0.1", "Value 0.1", "Value 1", "Told everything"],
         ["Equipoise 0.25", "Equipoise 1", "Bonus 0.03", "Bonus 0.1", "Value 0.1", "Value 1", "Told everything"]),
        ("infofew", "stage9-few", ["Equipoise 0.25", "Equipoise 0.25, value", "New choices, value 0.03", "New choices, value 0.3", "Bonus 0.03", "Told everything"],
         ["Equipoise 0.25", "\\quad by value", "Value 0.03, new", "Value 0.3, new", "Bonus 0.03", "Told everything"])):
    f = info_gains(tag, rules)
    table(name, "World & " + " & ".join(heads), [[c, *f(c)] for c in read(tag, "mean36").condition], "l" + "r" * len(rules))
rules, rows = ["New choices, value 0.03", "Equipoise 0.25"], []
for tag, c, label in (("stage9-confirm", "3 a month, all comply", "3 a month, all comply (main test)"),
                      ("stage9-confirm", "3 a month", "3 a month, overrides"),
                      ("stage9-confirm", "8 a month, all comply", "8 a month, all comply"),
                      ("stage9-default", "Default", "8 a month, overrides (default)"),
                      ("stage9-confirm", "1 a month, all comply", "1 a month, all comply"),
                      ("stage9-confirm", "1 a month, drugs at start", "1 a month, overrides, all drugs at start")):
    rows.append([label, num(read(tag, "good_found").set_index("condition").Selfish[c]), *info_gains(tag, rules)(c)])
table("infoconfirm", "World & Proven, selfish & Value 0.03, new choices & Equipoise 0.25", rows, "lrrr")

# ---- Hostile worlds
if glob.glob(os.path.join(latest("stage6"), "paired_differences.csv")):
    m = read("stage6", "mean36").set_index("regime"); W = list(m.columns)
    table("hostile", "Regime & " + " & ".join(["Default", "Mirages 20%", "Mirages 40%", "Either-or", "Bad data", "All"]).replace("%", r"\%"),
          [[r, *[num(v) for v in m.loc[r]]] for r in m.index], "l" + "r" * len(W))
    forest("stage6", W, ["Trials, progression", "Trials, survival", "Adaptive trials"],
           {"GCTA + both": (VIOLET, "GCTA + safety stop + death watch"), "GCTA": (ORANGE, "GCTA, full"),
            "GCTA, equal access": (YELLOW, "GCTA, equal access")}, "hostile", 3.4)
