# Difference in mean computation time between two methods, t_other − t_CAMPS-PP,
# against the number of doped triples per sample, one curve per run. Positive:
# CAMPS-PP is faster. Run from the repo root, with the run ids as arguments:
#
#   gnuplot -c plotting/plot_comptime_diff.plt                 # the default runs below
#   gnuplot -c plotting/plot_comptime_diff.plt RUN-ID...       # the given runs
#   gnuplot -c plotting/plot_comptime_diff.plt other=camps RUN-ID...
#   gnuplot -c plotting/plot_comptime_diff.plt xaxis=frac RUN-ID...
#
# other=pp|camps  the method compared with CAMPS-PP (default pp). A run that
#     didn't include both methods is skipped with a warning.
#
# Input: each run's comptime_prob_tm.txt (output/runs/<id>/files/output/
# Comptime_prob_tm), seven columns per method from column 2 + 7*j, j the
# method's 0-based position in the run's `methods` (run_dirs.sh method). The
# error bar is sqrt(se_other² + se_campspp²), the standard errors of the two
# means combined as if independent; an n where either method has NaN (not run,
# or all samples stopped on Pmax) is left out, and the x range ends at the
# last n with a difference.
#
# xaxis=n|frac  x axis: n, the doped triples per sample (default), or frac,
#     n divided by the circuit's (N-1)·N/2 triples (N from the run's header; a
#     run without N is skipped).
# ymin=…, ymax=…  the linear y range in s (default * and 10; * autoscales).
#     Differences outside it are clipped: drawn as a triangle on the edge they
#     cross, their lines and error bars cut at the border.
# Plots go to output/plots/<id1>+<id2>+…/CompTimes_diff_<other>_prob_tm.png
# (CompTimes_diff_<other>_frac_prob_tm.png for xaxis=frac).
default_runs = "20261124-082316-Comptime_prob_tm 20261130-083723-Comptime_prob_tm 20261130-094415-Comptime_prob_tm"
datadir = "output/Comptime_prob_tm"
other = "pp"
xaxis = "n"
ymin = "*"
ymax = "10"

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
diff(i) = mean(word(jb, i) + 0) - mean(word(ja, i) + 0)
err(i) = sqrt(se(word(jb, i) + 0)**2 + se(word(ja, i) + 0)**2)
# x value: n, or n over the (N-1)·N/2 triples of run i's circuit
ntot(i) = (word(ns, i) - 1) * word(ns, i) / 2.0
xv(i) = (xaxis eq "frac") ? column(1) / ntot(i) : column(1)
# A blank N (header without it) falls back to the run id
label(i) = (word(ns, i) eq "") ? word(ids, i) : sprintf("N = %s (%s)", word(ns, i), word(ids, i)[1:15])

set term png size 950, 650 font ",16"
set output plotdir."/CompTimes_diff_".other.(xaxis eq "frac" ? "_frac" : "")."_prob_tm.png"

set title "Doped XXZ circuit: t_{".other_title."} − t_{CAMPS-PP}" font ",22"
set xlabel (xaxis eq "frac") ? "Fraction of triples doped" : "Doped triples per sample"
set ylabel "Time difference (s)"
set xrange [0:*]

eval sprintf("set yrange [%s:%s]", ymin, ymax)
set grid ytics
set xzeroaxis lt -1

set key left center opaque samplen 1.5 width -3

# Clipped differences: the edge they cross, NaN for the others
hi = (ymax eq "*") ? NaN : ymax + 0
lo = (ymin eq "*") ? NaN : ymin + 0
clipped(d) = (d > hi) ? hi : (d < lo) ? lo : NaN

plot for [i = 1:words(ids)] word(files, i) using (xv(i) + 0*diff(i)):(diff(i)):(err(i)) with yerrorlines lt i lw 2 pt 7 title label(i), \
     for [i = 1:words(ids)] word(files, i) using (xv(i) + 0*diff(i)):(clipped(diff(i))):(diff(i) > 0 ? 9 : 11) with points lt i ps 2.5 pt variable notitle, \
     keyentry with points pt 9 ps 2 lc "black" title "off scale"
