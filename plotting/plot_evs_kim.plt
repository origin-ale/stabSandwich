# Mean ⟨P⟩ (observable = :string) or ⟨O⟩ (observable = :parities) per layer of the kicked
# Ising circuit, one curve per (ε_Y, ε_Z) block, no error bars.
#
# Input: evs_kim_<method>_<thl exponent>.txt as written by Dynamics_kim.jl.
# obs     "string" (default) or "parities": which default output folder to read,
#         output/Dynamics_kim or output/Dynamics_kim_parities
# dir     directory holding the file (default: the newest fetched run's copy of
#         that folder; run=<id> picks another, see run.plt)
# method  method tag in the file name (default "pp")
# thl     exponent suffix of the file name (default "10", i.e. thl 1e-10)
# ymin, ymax  y range (defaults: [-3.3:3.3] for the parity sum, [-1.1:1.1] for a
#         string; give one or both, a missing end keeps its default)
# Output: EVs_kim_<method>_<thl>.png in output/plots/<run id>.
#   gnuplot -e "dir='output/Dynamics_kim_N16'" plotting/plot_evs_kim.plt
#   gnuplot -e "obs='parities'" plotting/plot_evs_kim.plt
#   gnuplot -e "obs='parities'; thl='4'; ymin=0.7; ymax=1.02" plotting/plot_evs_kim.plt
if (!exists("obs")) { obs = "string" }
datadir = (obs eq "parities") ? "output/Dynamics_kim_parities" : "output/Dynamics_kim"
load "plotting/run.plt"
if (!exists("dir")) { dir = rundir }
plotdir = plot_dir(dir)
if (!exists("method")) { method = "pp" }
if (!exists("thl")) { thl = "10" }

input = dir.'/evs_kim_'.method.'_'.thl.'.txt'

# Pair labels from the file's "# ε_Y = <ε_Y>, ε_Z = <ε_Z>" block headers, in block order,
# as "<ε_Y>,<ε_Z>" words
pairs = system(sprintf("grep -a '^# ε_Y =' '%s' | sed 's/^# ε_Y = \\([^,]*\\), ε_Z = \\(.*\\)$/\\1,\\2/'", input))
nb = words(pairs)
if (nb == 0) {
  print sprintf("plot_evs_kim.plt: no '# ε_Y = …, ε_Z = …' blocks in %s", input)
  exit status 1
}

set term pngcairo size 900, 600 font ",14"
set output plotdir."/EVs_kim_".method."_".thl.".png"
set title nqubits(input)."-qubit kicked Ising, ".method." (thl 10^{-".thl."})"
set xlabel "Layer"
# y label from the header: "P = <label>" (:string) or the parity sum (:parities); a long
# string label (e.g. a global parity) becomes ⟨P⟩ with its number of sites
plabel = system(sprintf("grep -a -m1 '^# Cycle' '%s' | sed -n 's/.*, P = \\([^;]*\\);.*/\\1/p'", input))
if (strlen(plabel) == 0) {
  set ylabel "⟨X^{⊗N} + Y^{⊗N} + Z^{⊗N}⟩"
  ylo = -3.3; yhi = 3.3
} else {
  if (strlen(plabel) <= 24) { set ylabel "⟨".plabel."⟩" } \
  else { set ylabel sprintf("⟨P⟩, %d-site string", words(plabel)) }
  ylo = -1.1; yhi = 1.1
}
if (exists("ymin")) { ylo = ymin }
if (exists("ymax")) { yhi = ymax }
set yrange [ylo:yhi]
set xrange [0:*]
set autoscale xfixmax
set key outside right title "(ε_Y, ε_Z)"

plot for [i=1:nb] input index (i - 1) using 1:2 \
     with linespoints pt 7 ps 0.8 title "(".word(pairs, i).")"
