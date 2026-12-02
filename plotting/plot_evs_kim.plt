# Mean ⟨Z_j⟩ (observable = :z) or ⟨P⟩ (observable = :string) per layer of the kicked Ising
# circuit, one curve per ε ≠ 0 block, no error bars.
#
# Input: evs_kim_<method>_<thl exponent>.txt as written by Dynamics_kim.jl.
# obs     "z" (default) or "string": which default output folder to read,
#         output/Dynamics_kim or output/Dynamics_kim_string
# dir     directory holding the file (default: the newest fetched run's copy of
#         that folder; run=<id> picks another, see run.plt)
# method  method tag in the file name (default "pp")
# thl     exponent suffix of the file name (default "10", i.e. thl 1e-10)
# col     data column to plot (default 2, the first site's mean; site k of the
#         header's sites list is column 2k; a :string file has only column 2)
# Output: EVs_kim_<method>_<thl>.png in output/plots/<run id>.
#   gnuplot -e "dir='output/Dynamics_kim_N16'" plotting/plot_evs_kim.plt
#   gnuplot -e "obs='string'" plotting/plot_evs_kim.plt
if (!exists("obs")) { obs = "z" }
datadir = (obs eq "string") ? "output/Dynamics_kim_string" : "output/Dynamics_kim"
load "plotting/run.plt"
if (!exists("dir")) { dir = rundir }
plotdir = plot_dir(dir)
if (!exists("method")) { method = "pp" }
if (!exists("thl")) { thl = "10" }
if (!exists("col")) { col = 2 }

input = dir.'/evs_kim_'.method.'_'.thl.'.txt'

# ε labels from the file's "# ε = …" block headers, in block order
epss = system(sprintf("grep -a '^# ε =' '%s' | sed 's/^# ε = //'", input))
nb = words(epss)
if (nb == 0) {
  print sprintf("plot_evs_kim.plt: no '# ε =' blocks in %s", input)
  exit status 1
}

set term pngcairo size 900, 600 font ",14"
set output plotdir."/EVs_kim_".method."_".thl.".png"
set title nqubits(input)."-qubit kicked Ising, ".method." (thl 10^{-".thl."})"
set xlabel "Layer"
# y label from the header: the string's label "P = <label>" (:string), else ⟨Z⟩; a long
# label (e.g. a global parity) becomes ⟨P⟩ with its number of sites
plabel = system(sprintf("grep -a -m1 '^# Cycle' '%s' | sed -n 's/.*, P = \\([^;]*\\);.*/\\1/p'", input))
if (strlen(plabel) == 0) {
  set ylabel "⟨Z⟩"
} else {
  if (strlen(plabel) <= 24) { set ylabel "⟨".plabel."⟩" } \
  else { set ylabel sprintf("⟨P⟩, %d-site string", words(plabel)) }
}
set xrange [0:*]
set autoscale xfixmax
set yrange [-1.1:1.1]
set key outside right title "ε"

# 0-based indices of the blocks with ε ≠ 0 (the noiseless block is left out)
idxs = ""
do for [i=1:nb] { if (word(epss, i) + 0 != 0) { idxs = idxs.sprintf(" %d", i - 1) } }
if (words(idxs) == 0) {
  print sprintf("plot_evs_kim.plt: no ε ≠ 0 blocks in %s", input)
  exit status 1
}

plot for [k=1:words(idxs)] input index (word(idxs, k) + 0) using 1:col \
     with linespoints pt 7 ps 0.8 title word(epss, word(idxs, k) + 1)
