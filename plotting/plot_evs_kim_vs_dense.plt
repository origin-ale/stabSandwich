# Kicked Ising ⟨O⟩ per layer of one or more Dynamics_kim.jl runs against a dense reference
# with the same (ε_Y, ε_Z) pairs in the same order, as small multiples (rows ε_Y, columns ε_Z):
#   EVs_kim_<method>_<thls>_vs_dense.png      method (points) over dense (line)
#   EVs_kim_<method>_<thls>_vs_dense_err.png  |method − dense| per layer, log scale
# <thls> is the runs' threshold exponents joined by "," (e.g. "3,4,5"); several runs are drawn
# together, ordered by threshold, in one blue ramp from light (loosest) to dark (tightest).
# Labels give the threshold of the file name; for campssrcpp they give both stages' thresholds
# from the file header, thl_{CAMPS} (campssrcpp_camps_thl) and thl_{PP} (campssrcpp_thl).
#
# Input: evs_kim_<method>_<thl>.txt as written by Dynamics_kim.jl, and a dense file in
# the same format (one block per pair, "# ε_Y = …, ε_Z = …" headers), e.g. the
# output/Dynamics_kim_dense_parities/evs_kim_dense_exact_pi<d>_N<N>.txt grids.
# obs     "parities" (default) or "string": which default output folder to read
# dir     directory holding the method file (default: the newest fetched run's copy;
#         run=<id> picks another, see run.plt)
# runs    several run ids, space-separated (up to 4), instead of dir / run
# method  method tag, e.g. "pp" or "mps" (default: the one method the runs' evs_kim files
#         hold; asks for method= if they hold several)
# thl     exponent suffix of the file name (default, per run: that of the newest
#         evs_kim_<method>_<thl>.txt in its dir, e.g. "5" for a pp_thl=1e-5 run)
# dense   dense reference file (default output/Dynamics_kim_dense_parities/
#         evs_kim_dense_exact_pi32_N<N>.txt, N that of the runs); all runs must have its N
# ymin, ymax  y range of the overlay (default [-0.25:1.1], which suits N = 16; give one or
#         both, a missing end keeps its default; tics then autoscale), e.g. ymin=-1.05;
#         ymax=-0.3 for N = 18
# Output: output/plots/<run id>/ (<id1>+<id2>+… for several runs). Stops if a run's pairs
# differ from the dense file's.
#   gnuplot plotting/plot_evs_kim_vs_dense.plt
#   gnuplot -e "run='20261204-102936-Dynamics_kim'; thl='6'" plotting/plot_evs_kim_vs_dense.plt
#   gnuplot -e "runs='20261204-121714-Dynamics_kim 20261204-113511-Dynamics_kim 20261204-115330-Dynamics_kim'" plotting/plot_evs_kim_vs_dense.plt
#   gnuplot -e "runs='20261204-131337-Dynamics_kim 20261204-130316-Dynamics_kim'" plotting/plot_evs_kim_vs_dense.plt   (MPS)
if (!exists("obs")) { obs = "parities" }
datadir = (obs eq "parities") ? "output/Dynamics_kim_parities" : "output/Dynamics_kim"
load "plotting/run.plt"

if (exists("runs")) {
  dirs = ""
  do for [r in runs] {
    _d = system(sprintf("plotting/run_dirs.sh data '%s' '%s'", datadir, r))
    if (strlen(_d) == 0) { exit status 1 }
    dirs = dirs." "._d
  }
} else {
  if (!exists("dir")) { dir = rundir }
  dirs = dir
}
if (words(dirs) > 4) {
  print "plot_evs_kim_vs_dense.plt: at most 4 runs"
  exit status 1
}
plotdir = system("plotting/run_dirs.sh plotdir ".dirs)

# Default method: the one method of the dirs' evs_kim_<method>_<thl>.txt files (not *_full);
# all runs must share it, so that the ramp orders them by threshold alone
if (!exists("method")) {
  _all = system(sprintf("for d in %s; do ls \"$d\" 2>/dev/null; done | sed -En 's/^evs_kim_([a-z]+)_([0-9]+|exact)\\.txt$/\\1/p' | sort -u | tr '\\n' ' '", dirs))
  if (words(_all) != 1) {
    print sprintf("plot_evs_kim_vs_dense.plt: the runs hold methods [%s]; pick one with method='…'", _all)
    exit status 1
  }
  method = word(_all, 1)
}

# One "<thl>:<file>" word per run, sorted by thl ("exact", from a threshold ≤ 0, last); thl
# defaults to the exponent of the dir's newest evs_kim_<method>_<thl>.txt (not *_full)
entries = ""
do for [d in dirs] {
  if (exists("thl")) { _t = thl } else {
    _t = system(sprintf("ls -t '%s' 2>/dev/null | sed -En 's/^evs_kim_%s_([0-9]+|exact)\\.txt$/\\1/p' | head -1", d, method))
    if (strlen(_t) == 0) {
      print sprintf("plot_evs_kim_vs_dense.plt: no evs_kim_%s_<thl>.txt in %s", method, d)
      exit status 1
    }
  }
  entries = entries." "._t.":".d."/evs_kim_".method."_"._t.".txt"
}
entries = system(sprintf("printf '%%s\\n' %s | awk -F: '{print ($1 == \"exact\" ? 1e9 : $1) \"\\t\" $0}' | sort -k1,1n | cut -f2 | tr '\\n' ' '", entries))
nr = words(entries)
thl_of(k) = (_e = word(entries, k), _e[1:strstrt(_e, ":") - 1])
file_of(k) = (_e = word(entries, k), _e[strstrt(_e, ":") + 1:])
thls = thl_of(1)
do for [k=2:nr] { thls = thls.",".thl_of(k) }

# Default dense file: the π/32 grid at the runs' N (that of the first run's file)
if (!exists("dense")) { dense = sprintf("output/Dynamics_kim_dense_parities/evs_kim_dense_exact_pi32_N%s.txt", nqubits(file_of(1))) }

do for [k=0:nr] {
  _f = (k == 0) ? dense : file_of(k)
  if (system(sprintf("test -r '%s' && echo 1", _f)) ne "1") {
    print sprintf("plot_evs_kim_vs_dense.plt: no file %s", _f)
    exit status 1
  }
}

# Pair headers of a file, as "<ε_Y> <ε_Z>" lines; each run's must agree with dense to 1e-12,
# and its N with dense's
pairsof(f) = sprintf("grep -a '^# ε_Y =' '%s' | sed 's/^# ε_Y = \\([^,]*\\), ε_Z = \\(.*\\)$/\\1 \\2/'", f)
Ndense = nqubits(dense)
do for [k=1:nr] {
  if (nqubits(file_of(k)) ne Ndense) {
    print sprintf("plot_evs_kim_vs_dense.plt: %s has N = %s, %s has N = %s", file_of(k), nqubits(file_of(k)), dense, Ndense)
    exit status 1
  }
  check = system(sprintf("{ %s; echo; %s; } | awk '!NF {f = 1; next} !f {y[++n] = $1; z[n] = $2; next} {m++; if ((y[m] - $1)^2 + (z[m] - $2)^2 > 1e-24) bad = 1} END {print n + 0, (bad || m != n) + 0}'", pairsof(file_of(k)), pairsof(dense)))
  nb = word(check, 1) + 0
  if (nb == 0 || word(check, 2) eq "1") {
    print sprintf("plot_evs_kim_vs_dense.plt: the pairs of %s and %s differ", file_of(k), dense)
    exit status 1
  }
}
input = file_of(1)
# Grid shape: columns = distinct ε_Z values
ncol = system(pairsof(input)." | awk '{print $2}' | sort -u | wc -l") + 0
nrow = int(ceil(nb * 1.0 / ncol))
# Pair labels "ε_Y = a, ε_Z = b" with a, b as kπ/m when they are (m ≤ 512), else 4 digits
labels = system(pairsof(input)." | awk 'function f(x,  m, k) { if (x == 0) return \"0\"; for (m = 1; m <= 512; m++) { k = x * m / 3.141592653589793; if ((k - int(k + 0.5))^2 < 1e-18) { k = int(k + 0.5); return (k == 1 ? \"\" : k) \"π\" (m == 1 ? \"\" : \"/\" m) } } return sprintf(\"%.4f\", x) } {printf \"%s,%s \", f($1), f($2)}'")
lab(i) = (_w = word(labels, i), _c = strstrt(_w, ","), sprintf("ε_Y = %s, ε_Z = %s", _w[1:_c-1], _w[_c+1:]))

# Block i of file f and dense side by side: layer, method value, dense value (method layers only)
joined(i, f) = sprintf("< awk -v b=%d 'FNR == 1 {g++; k = 0} /^# ε_Y/ {k++; next} /^#/ || !NF {next} k == b && g == 1 {m[$1] = $2} k == b && g == 2 && ($1 in m) {print $1, m[$1], $2}' '%s' '%s'", i, f, dense)

N = nqubits(input)
tmax = system(sprintf("head -1 '%s' | sed -n 's/.* t_max=\\([0-9]*\\).*/\\1/p'", input)) + 0
plabel = system(sprintf("grep -a -m1 '^# Cycle' '%s' | sed -n 's/.*, P = \\([^;]*\\);.*/\\1/p'", input))
olabel = (strlen(plabel) == 0) ? "⟨X^{⊗N} + Y^{⊗N} + Z^{⊗N}⟩" : "⟨".plabel."⟩"

# Colours: one run keeps blue points / red error; several take an ordinal blue ramp
# (validated light → dark, light end ≥ 2:1 on white), loosest threshold lightest
ramp = (nr == 2) ? "#84b9f3 #1b64be" : (nr == 3) ? "#84b9f3 #257de0 #0e3d7e" : "#84b9f3 #338ced #1b64be #0e3d7e"
pcol(k) = (nr == 1) ? "#1f5fa8" : word(ramp, k)
ecol(k) = (nr == 1) ? "#c0392b" : word(ramp, k)
# Concentric points, loosest largest, so coincident values stay visible
psz(k) = (nr == 1) ? 0.6 : 1.2 - 0.7 * (k - 1) / (nr - 1)
# Runs sharing a threshold (e.g. MPS runs differing only in mps_χmax) are told apart by
# their run id's time (HHMMSS), or their position for dirs outside output/runs
# Threshold labels. Combination methods report each stage's threshold from the file's header
# line (campssrcpp: CAMPS SVD campssrcpp_camps_thl, PP campssrcpp_thl; "?" if the header lacks
# it); the others the one in the file name. The title lists each stage's distinct values.
pow10(v) = (v <= 0) ? "exact" : sprintf("10^{%d}", floor(log10(v) + 0.5))
hdr(f, key) = system(sprintf("head -1 '%s' | tr ' ' '\\n' | sed -n 's/^%s=//p'", f, key))
stages = (method eq "campssrcpp") ? "CAMPS:campssrcpp_camps_thl PP:campssrcpp_thl" : ""
nst = (strlen(stages) == 0) ? 1 : words(stages)
array stvals[nst]   # per stage: the runs' values, one word per run
do for [s=1:nst] {
  stvals[s] = ""
  do for [k=1:nr] {
    if (strlen(stages) == 0) {
      _v = (thl_of(k) eq "exact") ? "exact" : "10^{-".thl_of(k)."}"
    } else {
      _w = word(stages, s)
      _h = hdr(file_of(k), _w[strstrt(_w, ":") + 1:])
      _v = (strlen(_h) == 0) ? "?" : pow10(_h + 0)
    }
    stvals[s] = stvals[s]." "._v
  }
}
stpre(s) = (strlen(stages) == 0) ? "thl " : (_w = word(stages, s), "thl_{"._w[1:strstrt(_w, ":") - 1]."} ")
array blab[nr]
do for [k=1:nr] {
  blab[k] = ""
  do for [s=1:nst] { blab[k] = blab[k].(s > 1 ? ", " : "").stpre(s).word(stvals[s], k) }
}
thl_title = ""
do for [s=1:nst] {
  _u = ""
  do for [k=1:nr] {
    _v = word(stvals[s], k)
    if (strstrt(" "._u." ", " "._v." ") == 0) { _u = _u.(strlen(_u) ? " " : "")._v }
  }
  _j = word(_u, 1)
  do for [j=2:words(_u)] { _j = _j.", ".word(_u, j) }
  thl_title = thl_title.(s > 1 ? "; " : "").stpre(s)._j
}
nsame(k) = sum [j=1:nr] (blab[j] eq blab[k] ? 1 : 0)
rid_of(k) = (_r = system(sprintf("echo '%s' | sed -n 's|^output/runs/[0-9]*-\\([0-9]*\\)-.*|\\1|p'", file_of(k))), strlen(_r) ? "run "._r : sprintf("#%d", k))
tlab(k) = blab[k].(nsame(k) > 1 ? " (".rid_of(k).")" : "")

set term pngcairo size 1500, 1300 font ",11"
set grid
set xrange [0:tmax]
set xtics 0, 8, tmax
set key samplen 2 spacing 1.1 font ",10" opaque box lc rgb "#cccccc"
mp_opts = sprintf("layout %d,%d rowsfirst margins 0.05,0.99,0.05,0.92 spacing 0.035,0.055", nrow, ncol)
# The legend sits in the first panel only (several runs)
keyfor(i, k) = (nr > 1 && i == 1) ? tlab(k) : ""

# 1. Overlay
set output plotdir."/EVs_kim_".method."_".thls."_vs_dense.png"
set yrange [(exists("ymin") ? ymin : -0.25):(exists("ymax") ? ymax : 1.1)]
if (exists("ymin") || exists("ymax")) { set ytics autofreq } else { set ytics -0.25, 0.25, 1 }
set key bottom left
eval "set multiplot ".mp_opts." title sprintf(\"%s-qubit kicked Ising, %s vs layer: %s (%s, points) and dense (line); rows ε_Y, columns ε_Z\", N, olabel, method, thl_title) font \",14\""
do for [i=1:nb] {
  set title lab(i)
  if (nr > 1 && i == 1) { set key } else { unset key }
  plot dense index (i - 1) using 1:2 with lines lw 2 lc rgb "#888888" title "dense", \
       for [k=1:nr] file_of(k) index (i - 1) using 1:2 with points pt 7 ps psz(k) lc rgb pcol(k) title keyfor(i, k)
}
unset multiplot

# 2. Error
set output plotdir."/EVs_kim_".method."_".thls."_vs_dense_err.png"
# (range before the log scale: the overlay's may be all negative, e.g. ymax=-0.3)
set yrange [1e-16:1]
set logscale y
set format y "10^{%L}"
set ytics 1e-16, 1e4, 1
set key top right
eval "set multiplot ".mp_opts." title sprintf(\"%s-qubit kicked Ising, absolute error of %s vs dense, %s per layer (%s; exact zeros not drawn)\", N, method, olabel, thl_title) font \",14\""
do for [i=1:nb] {
  set title lab(i)
  if (nr > 1 && i == 1) { set key } else { unset key }
  plot for [k=1:nr] joined(i, file_of(k)) using 1:(abs($2 - $3) > 0 ? abs($2 - $3) : NaN) \
       with linespoints pt 7 ps 0.45 lw 1.5 lc rgb ecol(k) title keyfor(i, k)
}
unset multiplot
