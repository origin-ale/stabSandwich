# Mean ⟨Z_j⟩ per layer of the kicked Ising circuit, one curve per ε ≠ 0 block, no error bars.
#
# Input: evs_kim_<method>_<thl exponent>.txt as written by Comptime_kim.jl.
# dir     directory holding the file (default: the newest fetched run's copy of
#         output/Comptime_kim; run=<id> picks another, see run.plt)
# method  method tag in the file name (default "pp")
# thl     exponent suffix of the file name (default "10", i.e. thl 1e-10)
# col     data column to plot (default 2, the first site's mean; site k of the
#         header's sites list is column 2k)
# Output: EVs_kim_<method>_<thl>.png in output/plots/<run id>.
#   gnuplot -e "dir='output/Comptime_kim_N16'" plotting/plot_evs_kim.plt
datadir = "output/Comptime_kim"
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
set ylabel "⟨Z⟩"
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
