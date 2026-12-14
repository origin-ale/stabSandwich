# Weight_xxz.jl (PP weight truncation): computation time and max error vs doping count, one curve
# per max_weight. Reads the method's summary and per-run files from a run's output directory.
# Run from anywhere, under the C locale:
#   LC_ALL=C gnuplot -e "D='<dir with weight_xxz_<m>.txt>'; out='<plot dir>'; m='campspp'" plotting/plot_weight_xxz.plt
# Writes out/weight_xxz_<m>.png: left, mean time (s) vs doping count; right, mean max |err| vs doping
# count (convergence estimate: against the same method at the highest cap, wmax = last word of ws,
# whose own errors are NaN and not drawn). Large markers: mean over the samples (bars: std. err.);
# faint points: single samples. Exact zero errors are drawn on the "0" row below the log axis.
if (!exists("m")) m = "campspp"
ws = "4 6 8"                                 # the run's max_weights, ascending
wmax = word(ws, words(ws))
wcol = "#e0602a #1f78d1 #00a07f"
wfaint = "#90e0602a #901f78d1 #9000a07f"
wpt = "5 7 9"
woff = "-0.8 0 0.8"                          # small x offsets so the bars do not overlap
res = 2
sum = D."/weight_xxz_".m.".txt"
runs = D."/runs_weight_xxz_".m.".txt"
# flat tables of one cap (column c of the file is the max_weight): n, max_weight, then the
# original columns; filtered in awk so that the lines join the doping counts
flat(f, c, w) = sprintf("< LC_ALL=C awk '/^# n =/{n=$4; next} /^#/||!NF{next} $%d == %d {print n, $0}' '%s'", c, w, f)
sumw(w) = flat(sum, 1, w)
runw(w) = flat(runs, 2, w)
zr = 5e-6                                    # where exact zero errors are drawn
ez(y) = (y > 0 ? y : zr)
off(w) = word(woff, int(w - 2) / 2) + 0

set term pngcairo size 1500 * res, 620 * res font ",11" fontscale res linewidth res pointscale res
set output out."/weight_xxz_".m.".png"
set grid xtics ytics lt 1 lw 1 lc rgb "#c8c8c8" dt 3
set border lc rgb "#444444"
set multiplot layout 1,2 margins 0.06,0.99,0.12,0.86 spacing 0.07,0 \
    title "Weight\\_xxz.jl, ".(m eq "campspp" ? "CAMPS-PP" : m eq "campssrcpp" ? "CAMPS-SRC-PP" : "PP"). \
          " with the PP part capped at Pauli weight w, N = 46, t = 23, 5 samples per doping count\n" . \
          "large markers: mean over the samples (bars: std. err.); faint points: single samples" font ",13"
set xlabel "doping count n"
set xrange [5:80]; set xtics (10, 20, 40, 75)

set title "computation time"
set logscale y; set format y "%g"
set yrange [0.5:40]; set ytics (0.5, 1, 2, 5, 10, 20, 40)
set ylabel "time (s)"
set key top left Left reverse samplen 1.5 font ",11"
plot for [j=1:3] runw(word(ws, j) + 0) using ($1 + off($3)):4 with points pt (word(wpt, j) - 1) ps 0.7 lc rgb word(wfaint, j) notitle, \
     for [j=1:3] sumw(word(ws, j) + 0) using ($1 + off($2)):3:4 with yerrorlines pt (word(wpt, j) + 0) ps 1.1 lw 2 lc rgb word(wcol, j) title "w = ".word(ws, j)

set title "max |err| over the layers, against w = ".wmax." (convergence estimate)"
set format y "10^{%T}"
set yrange [2.5e-6:1]; set ytics 1e-5, 10, 1; set ytics add ("0" zr)
set arrow 1 from graph 0, first 1e-5 to graph 1, first 1e-5 nohead lw 1.5 lc rgb "#666666" dt 2
set label 1 "exactly 0" at graph 0.02, first 7e-6 left font ",10" tc rgb "#666666"
set key top left Left reverse samplen 1.5 font ",11" width 1
set ylabel "max |err|"
plot for [j=1:words(ws)-1] runw(word(ws, j) + 0) using ($1 + off($3)):(ez($8)) with points pt (word(wpt, j) - 1) ps 0.7 lc rgb word(wfaint, j) notitle, \
     for [j=1:words(ws)-1] sumw(word(ws, j) + 0) using ($1 + off($2)):(ez($6)):($6 > 0 ? $7 : 0) with yerrorbars pt (word(wpt, j) + 0) ps 1.1 lw 2 lc rgb word(wcol, j) title "w = ".word(ws, j)
unset multiplot
