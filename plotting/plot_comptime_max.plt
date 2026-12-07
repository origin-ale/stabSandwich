# Highest mean computation time per method against the qubit number N, one
# point per run: the largest of the method's per-n mean times (over the
# samples at one n, doped triples per sample), taken over the n at which every
# compared method recorded times; the error bar is that mean's standard error
# and the label the n it came from. Run from the repo root, with the run ids
# as arguments:
#
#   gnuplot -c plotting/plot_comptime_max.plt                 # the default runs below
#   gnuplot -c plotting/plot_comptime_max.plt RUN-ID...       # the given runs
#   gnuplot -c plotting/plot_comptime_max.plt methods=campspp,pp,camps RUN-ID...
#
# methods=a,b,…  the methods compared (default campspp,pp). Only the n where all
#     of them have times count, so every method's maximum is over the same n;
#     a run that lacks one of them is skipped with a warning.
#
# Input: each run's comptime_prob_tm.txt (output/runs/<id>/files/output/
# Comptime_prob_tm), seven columns per method from column 2 + 7*j, j the
# method's 0-based position in the header's methods=a,b,…: the mean is column
# 2 + 7*j, its standard error 3 + 7*j. Samples stopped on Pmax are not in them
# (Comptime_prob_tm.jl leaves them out of the statistics, and logs a WARNING
# per such sample), so a method's mean at an n can be over fewer samples than
# another's.
#
# Restricting to the n both methods reached caps each run at the smaller of
# their n cut-offs (pp_nmax, campspp_nmax, …). The cap still differs between
# runs, and the maximum grows with it: the label says which n it came from.
# A run that ended early (its record.txt status is not done: killed, out of
# memory) has no row for the n it died in, so its points are a lower bound
# (the plot doesn't mark them; the table's n_died column does).
#
# Plots go to output/plots/<id1>+<id2>+…/CompTimes_max_prob_tm.png, with the
# plotted table (method N mean se n_at_max n_died, -1 when the run finished)
# beside it as CompTimes_max_prob_tm.txt.
default_runs = "20261124-082316-Comptime_prob_tm 20261130-083723-Comptime_prob_tm 20261130-094415-Comptime_prob_tm 20261130-123342-Comptime_prob_tm 20261130-162055-Comptime_prob_tm"
datadir = "output/Comptime_prob_tm"
methods = "campspp,pp"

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

# One line per compared method (want, comma-separated) of a run: method N mean
# se n_at_max n_died, at the n of the highest mean; nothing when the run lacks one of them. Only the rows where
# every compared method has a time count. The awk program is a single-quoted
# gnuplot string, so no escapes are processed in it.
maxawk = 'NR == 1 { nw = split(want, W, ","); for (i = 1; i <= NF; i++) { if ($i ~ /^methods=/) { sub(/^methods=/, "", $i); k = split($i, M, ",") } else if ($i ~ /^N=/) { sub(/^N=/, "", $i); N = $i } else if ($i ~ /^magic_counts=/) { sub(/^magic_counts=/, "", $i); nc = split($i, C, ",") } } for (w = 1; w <= nw; w++) { J[w] = -1; for (j = 0; j < k; j++) if (M[j+1] == W[w]) J[w] = j; if (J[w] < 0) bad = 1 } next } bad || /^#/ || NF < 1 + 7*k { next } { last = $1; ok = 1; for (w = 1; w <= nw; w++) if ($(2 + 7*J[w]) == "NaN") ok = 0; if (!ok) next; for (w = 1; w <= nw; w++) { v = $(2 + 7*J[w]) + 0; if (!(w in mx) || v > mx[w]) { mx[w] = v; se[w] = $(3 + 7*J[w]); at[w] = $1 } } } END { if (bad) exit; died = -1; if (st != "" && st != "done") for (c = 1; c < nc; c++) if (C[c] == last) died = C[c+1]; for (w = 1; w <= nw; w++) if (w in mx) printf "%s %s %.6g %.6g %s %s\n", W[w], N, mx[w], se[w], at[w], died }'

rows = ""; files = ""
do for [r in runs] {
  d = system(sprintf("plotting/run_dirs.sh data '%s' '%s'", datadir, r))
  f = d.'/comptime_prob_tm.txt'
  if (strlen(d) == 0 || system(sprintf("test -f '%s' && echo 1", f)) ne "1") {
    print "plot_comptime_max.plt: skipping ".r." (no ".f.")"
  } else {
    if (system(sprintf("head -1 '%s' | grep -c ' N=[0-9]'", f)) + 0 == 0) {
      print "plot_comptime_max.plt: skipping ".r." (no N= in its header)"
    } else {
      st = system(sprintf("sed -n 's/^status: //p' 'output/runs/%s/record.txt' 2>/dev/null", r))
      out = system(sprintf("awk -v st='%s' -v want='%s' '%s' '%s'", st, methods, maxawk, f))
      if (strlen(out) == 0) {
        print "plot_comptime_max.plt: skipping ".r." (methods don't include all of ".methods.", or no row where they all have times)"
      } else {
        rows = rows.out."\n"; files = files." ".f
      }
    }
  }
}
if (strlen(rows) == 0) {
  print "plot_comptime_max.plt: no run left to plot"
  exit status 1
}
plotdir = system("plotting/run_dirs.sh plotdir".files)
table = plotdir."/CompTimes_max_prob_tm.txt"
system(sprintf("printf '# method N mean_time_s std_err_s n_at_max n_died(-1: run finished)\\n%%s' '%s' | sort -k1,1 -k2,2n > '%s'", rows, table))

# Methods present, in a fixed order; each with a title and a colour (checked for
# colour-blind separation as a set) and marker
allmethods = "campspp pp camps mps"
present(m) = system(sprintf("grep -c '^%s ' '%s'", m, table)) + 0 > 0
plotted = ""
do for [m in allmethods] { if (present(m)) { plotted = plotted." ".m } }
pos(m) = (m eq "campspp") ? 1 : (m eq "pp") ? 2 : (m eq "camps") ? 3 : 4
titleof(m) = word("CAMPS-PP PP CAMPS MPS", pos(m))
do for [k = 1:4] {
  set linetype k lc rgb word("#1f78d1 #e0602a #00a07f #c2307a", k) lw 2 pt (word("7 5 13 9", k) + 0) ps 1.5
}
# One x tic per run's N, and above it, on the top axis, the n its means come
# from (once per column; "a/b" in method order if the methods peak at different
# n), and under it that n as a percentage
# of the circuit's (N-1)·N/2 triples. Each point is labelled with its value.
ticawk = '!/^#/ { if (!($2 in seen)) { seen[$2] = 1; Ns[++k] = $2 } if (index("/" ns[$2] "/", "/" $5 "/") == 0) { ns[$2] = ns[$2] (ns[$2] == "" ? "" : "/") $5; fs[$2] = fs[$2] (fs[$2] == "" ? "" : "/") sprintf("%.1f%%%%", 100 * $5 / (($2 - 1) * $2 / 2)) } } END { for (i = 1; i <= k; i++) for (j = i + 1; j <= k; j++) if (Ns[j] + 0 < Ns[i] + 0) { t = Ns[i]; Ns[i] = Ns[j]; Ns[j] = t } for (i = 1; i <= k; i++) { x = x (i > 1 ? ", " : "") Ns[i]; x2 = x2 (i > 1 ? ", " : "") sprintf("\"n = %s%s\\n%s doped\" %s", ns[Ns[i]], "", fs[Ns[i]], Ns[i]) } print "set xtics (" x "); set x2tics (" x2 ")" }'
tickcmd = system(sprintf("awk '%s' '%s'", ticawk, table))
val = "sprintf(\"%.3g s\", $3)"

set term pngcairo size 950, 700 font ",16"
set output plotdir."/CompTimes_max_prob_tm.png"
set title "Doped XXZ circuit: highest mean time, at the n all methods ran" font ",20" offset 0, 0.5
set xlabel "N"
set ylabel "Highest mean time (s)"
set logscale y
set format y "10^{%T}"
set grid ytics lt 1 lw 1 lc rgb "#909090" dt 3
set border lc rgb "#444444"
eval tickcmd
set xtics nomirror
set x2tics nomirror font ",13" tc rgb "#333333"
set tmargin 5.5
set link x2
set offsets 3, 3, 0, 0
set autoscale xfix
set key bottom right
set bmargin 4.2

plot for [m in plotted] table using 2:(strcol(1) eq m ? $3 : NaN):4 with yerrorbars lt pos(m) ps 2.2 title titleof(m), \
     for [m in plotted] table using 2:(strcol(1) eq m ? $3 : NaN):(@val) with labels left offset 1.6, 0 font ",13" tc rgb "#333333" notitle
