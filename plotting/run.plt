# Shared run selection for the gnuplot scripts (logic in run_dirs.sh).
#
# Set `datadir` (the folder the simulation script writes, e.g.
# "output/Comptime_prob_tm") before loading. Optional override: run=<run id>
# (gnuplot -e "run='20261120-160717-Comptime_prob_tm'" …); an explicit `dir`
# (or dir_campspp/dir_pp) takes precedence over it.
#
# Defines
#   rundir       default input directory: output/runs/<run>/files/<datadir>, the
#                fetched run's own copy, for the run given as `run`, else for the
#                newest fetched run that wrote datadir; datadir itself if no
#                fetched run did
#   plot_dir(d)  output/plots/<run id>, the plot folder for the input dir(s) d
#                (space-separated), created if missing. For dirs outside
#                output/runs the "run id" is the dir's own name, e.g.
#                output/old/carlos_varseed -> output/plots/carlos_varseed.
if (exists("run")) {
  rundir = system(sprintf("plotting/run_dirs.sh data '%s' '%s'", datadir, run))
} else {
  rundir = system(sprintf("plotting/run_dirs.sh data '%s'", datadir))
}
#   method_pos(f, m)  method m's 0-based position in the methods= header of
#                file f, -1 if the run didn't include it, 0 for a file without
#                the header (old data, one method per file)
#   nqubits(f)   N from the "N=…" field of file f's header line, "?" if none
#   xxz_title(f)         "<N>-qubit XXZ circuit", N from file f's header
#   xxz_layers_title(f)  "<N>-qubit <N/2>-layer XXZ circuit" (Comptime_prob_tm.jl
#                runs N/2 layers); "?-qubit XXZ circuit" if f has no N
if (strlen(rundir) == 0) { exit status 1 }
plot_dir(d) = system("plotting/run_dirs.sh plotdir ".d)
method_pos(f, m) = system(sprintf("plotting/run_dirs.sh method '%s' '%s'", f, m)) + 0
nqubits(f) = (_nq = system(sprintf("plotting/run_dirs.sh N '%s'", f)), strlen(_nq) ? _nq : "?")
xxz_title(f) = nqubits(f)."-qubit XXZ circuit"
xxz_layers_title(f) = (_nq = nqubits(f), _nq eq "?" ? "?-qubit XXZ circuit" : sprintf("%s-qubit %d-layer XXZ circuit", _nq, int(_nq)/2))
