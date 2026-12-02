# Difference t_other − t_CAMPS-PP (or ratio t_other / t_CAMPS-PP) of the mean
# computation times of two methods, against the number of doped triples per
# sample, one curve per run. Positive difference, ratio above 1: CAMPS-PP is
# faster. Run from the repo root, with the run ids as arguments:
#
#   gnuplot -c plotting/plot_comptime_diff.plt                 # the default runs below
#   gnuplot -c plotting/plot_comptime_diff.plt RUN-ID...       # the given runs
#   gnuplot -c plotting/plot_comptime_diff.plt other=camps RUN-ID...
#   gnuplot -c plotting/plot_comptime_diff.plt xaxis=frac RUN-ID...
#   gnuplot -c plotting/plot_comptime_diff.plt quantity=ratio RUN-ID...
#
# other=pp|camps  the method compared with CAMPS-PP (default pp). A run that
#     didn't include both methods is skipped with a warning.
#
# Input: each run's comptime_prob_tm.txt (output/runs/<id>/files/output/
# Comptime_prob_tm), seven columns per method from column 2 + 7*j, j the
# method's 0-based position in the run's `methods` (run_dirs.sh method). The
# standard errors of the two means are combined as if independent: error bar
# sqrt(se_other² + se_campspp²) for the difference, ratio ×
# sqrt((se_other/t_other)² + (se_campspp/t_campspp)²) for the ratio. An n where
# either method has NaN (not run, or all samples stopped on Pmax) is left out,
# and the x range ends at the last n with a value.
#
# quantity=diff|ratio  the difference on a linear y axis (default), or the
#     ratio on a logarithmic one.
#
# xaxis=n|frac  x axis: n, the doped triples per sample (default), or frac,
#     n divided by the circuit's (N-1)·N/2 triples (N from the run's header; a
#     run without N is skipped).
# ymin=…, ymax=…  the y range (* autoscales; default * and 10 s for the
#     difference, * and * for the ratio). Values outside it are clipped: drawn
#     as a triangle on the edge they cross, their lines and error bars cut at
#     the border.
# Plots go to output/plots/<id1>+<id2>+…/CompTimes_<quantity>_<other>_prob_tm.png
# (CompTimes_<quantity>_<other>_frac_prob_tm.png for xaxis=frac).
default_runs = "20261124-082316-Comptime_prob_tm 20261130-083723-Comptime_prob_tm 20261130-094415-Comptime_prob_tm"
datadir = "output/Comptime_prob_tm"
other = "pp"
xaxis = "n"
quantity = "diff"
ymin = ""
ymax = ""

runs = ""
do for [i = 1:ARGC] {
  a = ARGV[i]
  if (strstrt(a, "=") > 0) {
    eval a[1:strstrt(a, "=") - 1]." = '".a[strstrt(a, "=") + 1:]."'"
  } else {
    runs = runs.(runs eq "" ? "" : " ").a
  }
}
if (runs eq "") { runs = default_runs }
if (other ne "pp" && other ne "camps") {
  print "plot_comptime_diff.plt: other must be pp or camps, not ".other
  exit status 1
}
other_title = (other eq "pp") ? "PP" : "CAMPS"
if (xaxis ne "n" && xaxis ne "frac") {
  print "plot_comptime_diff.plt: xaxis must be n or frac, not ".xaxis
  exit status 1
}
if (quantity ne "diff" && quantity ne "ratio") {
  print "plot_comptime_diff.plt: quantity must be diff or ratio, not ".quantity
  exit status 1
}
if (ymin eq "") { ymin = "*" }
if (ymax eq "") { ymax = (quantity eq "diff") ? "10" : "*" }

# Keep the runs that include both methods; record each one's file, columns and N
ids = ""; files = ""; ja = ""; jb = ""; ns = ""
do for [r in runs] {
  d = system(sprintf("plotting/run_dirs.sh data '%s' '%s'", datadir, r))
  f = d.'/comptime_prob_tm.txt'
  if (strlen(d) == 0 || system(sprintf("test -f '%s' && echo 1", f)) ne "1") {
    print "plot_comptime_diff.plt: skipping ".r." (no ".f.")"
  } else {
    a = system(sprintf("plotting/run_dirs.sh method '%s' campspp", f)) + 0
    b = system(sprintf("plotting/run_dirs.sh method '%s' '%s'", f, other)) + 0
    if (a < 0 || b < 0) {
      print "plot_comptime_diff.plt: skipping ".r." (methods don't include both campspp and ".other.")"
    } else {
      nq = system(sprintf("head -1 '%s' | grep -o ' N=[0-9]*' | cut -d= -f2", f))
      if (xaxis eq "frac" && nq eq "") {
        print "plot_comptime_diff.plt: skipping ".r." (no N= in its header, needed for xaxis=frac)"
      } else {
        ids = ids." ".r; files = files." ".f; ja = ja." ".a; jb = jb." ".b; ns = ns." ".nq
      }
    }
  }
}
if (words(ids) == 0) {
  print "plot_comptime_diff.plt: no run left to plot"
  exit status 1
}
plotdir = system("plotting/run_dirs.sh plotdir".files)

mean(j) = column(2 + 7*j)
se(j) = column(3 + 7*j)
ta(i) = mean(word(ja, i) + 0)
tb(i) = mean(word(jb, i) + 0)
sa(i) = se(word(ja, i) + 0)
sb(i) = se(word(jb, i) + 0)
diff(i) = tb(i) - ta(i)
ratio(i) = tb(i) / ta(i)
val(i) = (quantity eq "diff") ? diff(i) : ratio(i)
err(i) = (quantity eq "diff") ? sqrt(sb(i)**2 + sa(i)**2) : ratio(i) * sqrt((sb(i)/tb(i))**2 + (sa(i)/ta(i))**2)
# x value: n, or n over the (N-1)·N/2 triples of run i's circuit
ntot(i) = (word(ns, i) - 1) * word(ns, i) / 2.0
xv(i) = (xaxis eq "frac") ? column(1) / ntot(i) : column(1)
# A blank N (header without it) falls back to the run id
label(i) = (word(ns, i) eq "") ? word(ids, i) : sprintf("N = %s (%s)", word(ns, i), word(ids, i)[1:15])

set term png size 950, 650 font ",16"
set output plotdir."/CompTimes_".quantity."_".other.(xaxis eq "frac" ? "_frac" : "")."_prob_tm.png"

set title sprintf("Doped XXZ circuit: t_{%s} %s t_{CAMPS-PP}", other_title, (quantity eq "diff") ? "−" : "/") font ",22"
set xlabel (xaxis eq "frac") ? "Fraction of triples doped" : "Doped triples per sample"
set ylabel (quantity eq "diff") ? "Time difference (s)" : "Time ratio"
set xrange [0:*]

eval sprintf("set yrange [%s:%s]", ymin, ymax)
set grid ytics
if (quantity eq "diff") {
  set xzeroaxis lt -1
} else {
  set logscale y
  set format y "%g"
  set arrow from graph 0, first 1 to graph 1, first 1 nohead lt -1
}

# Where each plot has room: left centre for the difference, top left for the ratio
if (quantity eq "diff") { set key left center } else { set key left top }
set key opaque samplen 1.5 width -3

# Clipped values: the edge they cross, NaN for the others
hi = (ymax eq "*") ? NaN : ymax + 0
lo = (ymin eq "*") ? NaN : ymin + 0
clipped(d) = (d > hi) ? hi : (d < lo) ? lo : NaN
# Key entry for the clip triangles, only when there is a limit to clip at
offkey = (hi == hi || lo == lo) ? ", keyentry with points pt 9 ps 2 lc 'black' title 'off scale'" : ""

plot for [i = 1:words(ids)] word(files, i) using (xv(i) + 0*val(i)):(val(i)):(err(i)) with yerrorlines lt i lw 2 pt 7 title label(i), \
     for [i = 1:words(ids)] word(files, i) using (xv(i) + 0*val(i)):(clipped(val(i))):(val(i) > hi ? 9 : 11) with points lt i ps 2.5 pt variable notitle @offkey
