# Kicked Ising ⟨O⟩ per layer of every method of one Dynamics_kim.jl run against a dense
# reference with the same (ε_Y, ε_Z) pairs in the same order, as small multiples (rows ε_Y,
# columns ε_Z), in the style of plot_evs_kim_vs_dense.plt (which compares several runs of one
# method):
#   EVs_kim_<methods>_vs_dense.png      methods (points) over dense (line)
#   EVs_kim_<methods>_vs_dense_err.png  |method − dense| per layer, log scale
# <methods> is the method tags joined by "," in the order of the run's methods= header.
# Each method has its own colour and marker shape, in method order, as the curves of
# plot_comptime_diff.plt (the shape keeps methods apart for colour-blind readers and in
# greyscale); points are concentric, first method largest, so coincident values stay visible.
# The x axes show layers 0 to xmax.
# Labels give the threshold of the file name; for campssrcpp both stages' thresholds from the
# file header, thl_{CAMPS} (campssrcpp_camps_thl) and thl_{PP} (campssrcpp_thl).
#
# Input: evs_kim_<method>_<thl>.txt as written by Dynamics_kim.jl, and a dense file in the
# same format (one block per pair, "# ε_Y = …, ε_Z = …" headers).
# obs      "parities" (default) or "string": which default output folder to read
# dir      directory holding the run's files (default: the newest fetched run's copy;
#          run=<id> picks another, see run.plt)
# methods  method tags, space-separated (default: every method with an evs_kim_<method>_<thl>.txt
#          in dir, at most 5)
# dense    dense reference file (default output/Dynamics_kim_dense_parities/
#          evs_kim_dense_exact_pi32_N<N>.txt, N that of the run); must have the run's N
# xmax     last layer shown (default 16; xmax=0 shows the run's t_max)
# ymin, ymax  y range of the overlay (default [-0.25:1.1], which suits N = 16; give one or
#          both, a missing end keeps its default; tics then autoscale), e.g. ymin=-1.05;
#          ymax=-0.3 for N = 18
# res      resolution factor (default 2): the 1500×1300 layout drawn at res times the pixels,
#          fonts, lines and points scaled with it
# Per method, the newest evs_kim_<method>_<thl>.txt (not *_full) of dir is read.
# Output: output/plots/<run id>/. Stops if a method's pairs differ from the dense file's.
#   gnuplot plotting/plot_evs_kim_methods_vs_dense.plt
#   gnuplot -e "run='20261204-165317-Dynamics_kim'" plotting/plot_evs_kim_methods_vs_dense.plt
#   gnuplot -e "methods='campspp campssrcpp pp'" plotting/plot_evs_kim_methods_vs_dense.plt
if (!exists("obs")) { obs = "parities" }
datadir = (obs eq "parities") ? "output/Dynamics_kim_parities" : "output/Dynamics_kim"
load "plotting/run.plt"
if (!exists("dir")) { dir = rundir }
plotdir = plot_dir(dir)

# Methods present in dir (not *_full), in the order of their files' methods= header
_present = system(sprintf("ls '%s' 2>/dev/null | sed -En 's/^evs_kim_([a-z]+)_([0-9]+|exact)\\.txt$/\\1/p' | sort -u | tr '\\n' ' '", dir))
if (words(_present) == 0) {
  print sprintf("plot_evs_kim_methods_vs_dense.plt: no evs_kim_<method>_<thl>.txt in %s", dir)
  exit status 1
}
if (!exists("methods")) {
  _f1 = system(sprintf("ls '%s'/evs_kim_%s_*.txt | head -1", dir, word(_present, 1)))
  _hdr = system(sprintf("head -1 '%s' | grep -oE 'methods=[^ ]*' | cut -d= -f2 | tr ',' ' '", _f1))
  methods = ""
  do for [m in _hdr] { if (strstrt(" "._present." ", " ".m." ")) { methods = methods." ".m } }
  # Methods with a file but missing from the header go last
  do for [m in _present] { if (!strstrt(" ".methods." ", " ".m." ")) { methods = methods." ".m } }
}
nr = words(methods)
if (nr > 5) {
  print "plot_evs_kim_methods_vs_dense.plt: at most 5 methods; pick some with methods='…'"
  exit status 1
}

# Per method: the exponent of the dir's newest evs_kim_<method>_<thl>.txt (not *_full)
array mth[nr]
array mthl[nr]
array mfile[nr]
do for [k=1:nr] {
  mth[k] = word(methods, k)
  mthl[k] = system(sprintf("ls -t '%s' 2>/dev/null | sed -En 's/^evs_kim_%s_([0-9]+|exact)\\.txt$/\\1/p' | head -1", dir, mth[k]))
  if (strlen(mthl[k]) == 0) {
    print sprintf("plot_evs_kim_methods_vs_dense.plt: no evs_kim_%s_<thl>.txt in %s", mth[k], dir)
    exit status 1
  }
  mfile[k] = dir."/evs_kim_".mth[k]."_".mthl[k].".txt"
}
mtags = mth[1]
do for [k=2:nr] { mtags = mtags.",".mth[k] }

# Default dense file: the π/32 grid at the run's N (that of the first method's file)
if (!exists("dense")) { dense = sprintf("output/Dynamics_kim_dense_parities/evs_kim_dense_exact_pi32_N%s.txt", nqubits(mfile[1])) }

if (system(sprintf("test -r '%s' && echo 1", dense)) ne "1") {
  print sprintf("plot_evs_kim_methods_vs_dense.plt: no file %s", dense)
  exit status 1
}

# Pair headers of a file, as "<ε_Y> <ε_Z>" lines; each method's must agree with dense to 1e-12,
# and its N with dense's
pairsof(f) = sprintf("grep -a '^# ε_Y =' '%s' | sed 's/^# ε_Y = \\([^,]*\\), ε_Z = \\(.*\\)$/\\1 \\2/'", f)
Ndense = nqubits(dense)
do for [k=1:nr] {
  if (nqubits(mfile[k]) ne Ndense) {
    print sprintf("plot_evs_kim_methods_vs_dense.plt: %s has N = %s, %s has N = %s", mfile[k], nqubits(mfile[k]), dense, Ndense)
    exit status 1
  }
  check = system(sprintf("{ %s; echo; %s; } | awk '!NF {f = 1; next} !f {y[++n] = $1; z[n] = $2; next} {m++; if ((y[m] - $1)^2 + (z[m] - $2)^2 > 1e-24) bad = 1} END {print n + 0, (bad || m != n) + 0}'", pairsof(mfile[k]), pairsof(dense)))
  nb = word(check, 1) + 0
  if (nb == 0 || word(check, 2) eq "1") {
    print sprintf("plot_evs_kim_methods_vs_dense.plt: the pairs of %s and %s differ", mfile[k], dense)
    exit status 1
  }
}
input = mfile[1]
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

# Colour and marker per method, in method order, as plot_comptime_diff.plt: near-black,
# then four hues checked for colour-blind separation (all pairs); the shapes are the
# secondary encoding
array col[nr]
array mk[nr]
do for [k=1:nr] {
  col[k] = word("#222222 #1f78d1 #00a07f #e0602a #c2307a", k)
  mk[k] = word("7 5 13 4 6", k) + 0
}
# Concentric points, first method largest
psz(k) = (nr == 1) ? 1.4 : 2.0 - 0.6 * (k - 1) / (nr - 1)
if (!exists("xmax")) { xmax = 16 }
xmax = (xmax <= 0 || xmax > tmax) ? tmax : xmax

# Threshold labels: campssrcpp reports both stages' thresholds from the file's header line
# (CAMPS SVD campssrcpp_camps_thl, PP campssrcpp_thl; "?" if the header lacks it), the others
# the one in the file name
pow10(v) = (v <= 0) ? "exact" : sprintf("10^{%d}", floor(log10(v) + 0.5))
hdr(f, key) = system(sprintf("head -1 '%s' | tr ' ' '\\n' | sed -n 's/^%s=//p'", f, key))
hpow(f, key) = (_h = hdr(f, key), strlen(_h) ? pow10(_h + 0) : "?")
fthl(k) = (mthl[k] eq "exact") ? "exact" : "10^{-".mthl[k]."}"
array blab[nr]
do for [k=1:nr] {
  blab[k] = (mth[k] eq "campssrcpp") \
    ? sprintf("%s, thl_{CAMPS} %s, thl_{PP} %s", mth[k], hpow(mfile[k], "campssrcpp_camps_thl"), hpow(mfile[k], "campssrcpp_thl")) \
    : sprintf("%s, thl %s", mth[k], fthl(k))
}

if (!exists("res")) { res = 2 }
set term pngcairo size 1500 * res, 1300 * res font ",11" fontscale res linewidth res pointscale res
# Panel state, set again after the legend plot of the overlay (border 31: "set border" with
# options alone keeps the legend plot's unset border)
panel_open = "set border 31 lc rgb \"#444444\"; set grid ytics lt 1 lw 1 lc rgb \"#909090\" dt 3; set tics; " \
  .sprintf("set xtics 0, %d, xmax; set xrange [0:xmax]; unset key; ", xmax > 16 ? 8 : 4) \
  ."set lmargin; set rmargin; set tmargin; set bmargin"
mp_opts = sprintf("layout %d,%d rowsfirst margins 0.05,0.99,0.05,0.885 spacing 0.035,0.055", nrow, ncol)
# The legend (two rows: the campssrcpp label is too wide for one) under the title, as a
# key-only plot after the panels: an empty plot area
# spanning the panels' width (a panel's own key would wrap to that panel's width)
legend_open = "set lmargin at screen 0.05; set rmargin at screen 0.99; set tmargin at screen 0.94; set bmargin at screen 0.93; " \
  ."unset title; unset border; unset tics; unset grid; unset logscale y; set xrange [0:1]; set yrange [0:1]; " \
  ."set key at screen 0.52, 0.932 center center horizontal maxrows 2 Left reverse samplen 1.5 width 2 spacing 1.6 font \",11\""

# 1. Overlay
set output plotdir."/EVs_kim_".mtags."_vs_dense.png"
eval panel_open
set yrange [(exists("ymin") ? ymin : -0.25):(exists("ymax") ? ymax : 1.1)]
if (exists("ymin") || exists("ymax")) { set ytics autofreq } else { set ytics -0.25, 0.25, 1 }
eval "set multiplot ".mp_opts." title sprintf(\"%s-qubit kicked Ising, %s vs layer: all methods (points) and dense (line); rows ε_Y, columns ε_Z\", N, olabel) font \",14\""
do for [i=1:nb] {
  set title lab(i)
  plot dense index (i - 1) using 1:2 with lines lw 2 lc rgb "#888888" notitle, \
       for [k=1:nr] mfile[k] index (i - 1) using 1:2 with points pt mk[k] ps psz(k) lc rgb col[k] notitle
}
eval legend_open
plot NaN with lines lw 2 lc rgb "#888888" title "dense", \
     for [k=1:nr] keyentry with points pt mk[k] ps psz(k) lc rgb col[k] title blab[k]
unset multiplot

# 2. Error
set output plotdir."/EVs_kim_".mtags."_vs_dense_err.png"
eval panel_open
set logscale y
set yrange [1e-16:1]
set format y "10^{%L}"
set ytics 1e-16, 1e4, 1
eval "set multiplot ".mp_opts." title sprintf(\"%s-qubit kicked Ising, absolute error vs dense, %s per layer (exact zeros not drawn)\", N, olabel) font \",14\""
do for [i=1:nb] {
  set title lab(i)
  plot for [k=1:nr] joined(i, mfile[k]) using 1:(abs($2 - $3) > 0 ? abs($2 - $3) : NaN) \
       with linespoints pt mk[k] ps 0.9 lw 1.5 lc rgb col[k] notitle
}
eval legend_open
# (the NaN curve: gnuplot 6.0 fails an assertion on a plot of keyentries alone)
plot NaN notitle, for [k=1:nr] keyentry with linespoints pt mk[k] ps 1.2 lw 1.5 lc rgb col[k] title blab[k]
unset multiplot
