# Mean computation time (with its standard error) against the number of doped
# triples per sample (or the magic probability, in p-based data), for CAMPS-PP,
# CAMPS and PP; a method the run didn't include is left out.
#
# Input: comptime_prob_tm.txt as written by Comptime_prob_tm.jl, with seven
# columns per method (1 n or p, then per method mean, std.err, q1, median, q3, min,
# max), so method j (0-based, in the `methods` order of the run) starts at
# column 2 + 7*j.
#
# dir_campspp, dir_camps, dir_pp  directories holding each method's
#     comptime_prob_tm.txt (default for all: the newest fetched run's copy of
#     output/Comptime_prob_tm; run=<id> picks another, see run.plt). Once any is
#     given, only the methods given one are plotted.
# j_campspp, j_camps, j_pp  each method's 0-based position in its file's
#     `methods`; -1 leaves the method out (default: read from the file's
#     methods= header). See comptime_methods.plt.
# Plots go to output/plots/<run id> (<id1>+<id2> for dirs from two runs).
# Old data (one method per run):
#   gnuplot -e "dir_campspp='output/old/carlos_varseed64'; dir_pp='output/old/carlos_varseed_pp'" plotting/plot_comptime_prob_tm.plt
datadir = "output/Comptime_prob_tm"
load "plotting/run.plt"
load "plotting/comptime_methods.plt"
# Each method's file, line type (3 = dark red, set below) and title
fileof(m) = dirof(m).'/comptime_prob_tm.txt'
ltof(m) = pick(m, 1, 3, 2)
titleof(m) = pick(m, "CAMPS-PP, χ=64, thl=10^{-10}", "CAMPS, thl 10^{-12}", "PP, thl 10^{-10}")
col(j, q) = 2 + 7*j + q
# x axis: n (doped triples per sample) for count-mode runs, p for p-based data
xlab(f) = (system(sprintf("grep -ac 'magic_counts=' '%s'", f)) + 0 > 0) ? "Doped triples per sample" : "Magic probability"

set term png size 850, 600 font ",16"
set output plotdir."/CompTimes_prob_tm_graph.png"

set linetype 3 lc rgb "dark-red"

set title xxz_layers_title(fileof(word(mlist, 1))) font ",24"
set logscale y
set format y "%1g"
set xlabel xlab(fileof(word(mlist, 1)))
set ylabel "Time (s)"

set xrange [0:*]
# Lower end autoscaled: a 0 on a log axis is silently replaced by 0.1, which
# hid PP's sub-0.1 s times at low n.
set yrange [*:1000]

set key top left

plot for [m in mlist] fileof(m) using 1:col(jof(m),0):col(jof(m),1) with yerrorlines lt ltof(m) title titleof(m)
# Old χ = 128 and χ = 32 runs: output/old/carlos_varseed and output/old/carlos_varseed32
# input using 1:4:5 with yerrorlines title "CAMPS - search"\,
# input using 1:6:7 with yerrorlines title "MPS (thl 10^{-9})",\
