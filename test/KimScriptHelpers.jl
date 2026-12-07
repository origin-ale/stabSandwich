# Shared helpers of the KIM script tests (test/TestKimScript.jl for Dynamics_kim.jl,
# test/TestDenseKimScript.jl for dense_kim.jl): child-process runs, parsing of the output
# files, the §2 draws and observables, and the dense reference of the spec circuit.
# Moved out of TestKimScript.jl unchanged (step 5d of the hard-cap plan).
#
# Needs, in the including module: `ROOT`, `SCRIPT_DIR`, `DR` (DenseReference), KimSpec.jl,
# `Test`, `Random.MersenneTwister` and `Statistics` (mean, std, quantile).

"""
Run `script` in SCRIPT_DIR with `args` in a child process, in the working directory `dir`;
returns (exit code, stdout, stderr).
"""
function run_script(script, args...; threads = 1, dir = pwd())
  cmd = Cmd(`$(Base.julia_cmd()) --project=$ROOT --startup-file=no -t $threads $(joinpath(SCRIPT_DIR, script)) $args`; dir)
  obuf, ebuf = IOBuffer(), IOBuffer()
  proc = run(pipeline(ignorestatus(cmd); stdout = obuf, stderr = ebuf))
  return proc.exitcode, String(take!(obuf)), String(take!(ebuf))
end

maxabsdiff(a, b) = length(a) == length(b) ? maximum(abs.(a .- b); init = 0.0) : Inf

"Equal up to rounding (values are written at full precision), NaN = NaN."
same(a, b; atol = 1e-13, rtol = 1e-12) = length(a) == length(b) &&
  all(isnan(x) ? isnan(y) : isapprox(x, y; atol, rtol) for (x, y) in zip(a, b))

"The seven summary columns of `xs`: mean, std. err., q1, median, q3, min, max (NaN if empty)."
summary7(xs) = isempty(xs) ? fill(NaN, 7) :
  [mean(xs), std(xs) / sqrt(length(xs)), quantile(xs, [0.25, 0.5, 0.75])..., minimum(xs), maximum(xs)]

"Run `@test` on each named check, printing the names of the failing ones."
function test_checks(r)
  @test !isempty(r)
  for (name, ok) in sort(collect(r))
    ok || println("FAILED check: ", name)
    @test ok
  end
end

# -- Parsing --------------------------------------------------------------------------------

const LABEL_RE = r"^# ε_Y = (\S+?), ε_Z = (\S+?)(, max sample = \d+)?$"

"The label strings of a pair: Float64 values as Julia prints them (§2)."
pairkey(p) = (string(Float64(p[1])), string(Float64(p[2])))

"Lines of `path` that look like a block label (`# ε_Y = …`, or a wrong one: ε, eps, n, p, μ)."
label_lines(path) = filter(l -> occursin(r"^# (ε_Y|ε_Z|ε|eps|n|p|μ) = ", l), readlines(path))

"""
Split `path` into its `# ε_Y = …, ε_Z = …` blocks: a vector of `((ε_Y, ε_Z) strings, lines)`
with each block's other non-empty lines. Lines before the first label are dropped.
"""
function pair_blocks(path)
  blocks = Tuple{Tuple{String, String}, Vector{String}}[]
  for l in eachline(path)
    m = match(LABEL_RE, l)
    if m !== nothing
      push!(blocks, ((String(m[1]), String(m[2])), String[]))
    elseif !isempty(blocks) && !isempty(strip(l))
      push!(blocks[end][2], l)
    end
  end
  return blocks
end

"Data rows (comments and blanks dropped) of `lines` as vectors of fields."
datarows(lines) = [split(l) for l in lines if !isempty(strip(l)) && !startswith(l, '#')]

"""
Per-run trajectories of a full file: `[(pair, [(run, layers, values), …]), …]` in file order,
or `nothing` if a `# sample`/`# run` header is out of sequence.
"""
function full_runs(path)
  (path === nothing || !isfile(path)) && return nothing
  out = []
  for (p, lines) in pair_blocks(path)
    runs = []
    for l in lines
      m = match(r"^# (?:sample|run) (\d+)$", l)
      if m !== nothing
        parse(Int, m[1]) == length(runs) + 1 || return nothing
        push!(runs, (parse(Int, m[1]), Int[], Float64[]))
      elseif !startswith(l, '#') && !isempty(runs)
        f = split(l)
        push!(runs[end][2], parse(Int, f[1])); push!(runs[end][3], parse(Float64, f[2]))
      end
    end
    push!(out, (p, runs))
  end
  return out
end

"Rows of each pair block of `path` as numbers: `[(pair strings, [row, …]), …]`."
block_rows(path) = (path !== nothing && isfile(path)) ?
  [(p, [parse.(Float64, f) for f in datarows(lines)]) for (p, lines) in pair_blocks(path)] : []

"The one file in `dir` whose name matches `re` (`nothing` if none or several)."
function onefile(dir, re)
  fs = filter(f -> occursin(re, f), readdir(dir))
  return length(fs) == 1 ? joinpath(dir, only(fs)) : nothing
end

"Some comment line of `path` ends with the header text `hdr` (initialize_output writes `# Cycle <hdr>`)."
has_header(path, hdr) = path !== nothing && isfile(path) &&
  any(l -> startswith(l, '#') && endswith(rstrip(l), hdr), readlines(path))

"The `layer => value` Dict of one run of a full file."
layerdict(layers, vals) = Dict(l => v for (l, v) in zip(layers, vals))

# -- Spec references ----------------------------------------------------------------------

"§2 `:random`: w of sample i at pair (εY, εZ); u = w[1:N] (Z), v = w[N+1:2N] (Y)."
spec_w(i, εY, εZ, N; rng_seed = 100) =
  2 .* rand(MersenneTwister(hash((rng_seed + i, Float64(εY), Float64(εZ)))), 2N) .- 1
spec_uv(i, εY, εZ, N) = (w = spec_w(i, εY, εZ, N); (w[1:N], w[N+1:2N]))

"Per-qubit deviations (ε_Z,j, ε_Y,j) of sample i at pair p = (εY, εZ)."
function deviations(mode, i, p, N)
  εY, εZ = p
  mode == :uniform && return (fill(Float64(εZ), N), fill(Float64(εY), N))
  u, v = spec_uv(i, εY, εZ, N)
  return (εZ .* u, εY .* v)
end

"§2 observables as lists of IXYZ strings (coefficient 1 each)."
string_terms(N, paulis, sites) = begin
  ps = length(paulis) == 1 ? fill(only(paulis), length(sites)) : collect(paulis)
  c = fill('I', N)
  for (σ, s) in zip(ps, sites)
    c[s] = only(string(σ))
  end
  [String(c)]
end
parity_terms(N) = ["X"^N, "Y"^N, "Z"^N]

"§2 label of P: `<σ_k><s_k>` in the given order, joined by single spaces."
spec_label(paulis, sites) = join(["$σ$s" for (σ, s) in
  zip(length(paulis) == 1 ? fill(only(paulis), length(sites)) : paulis, sites)], " ")

const PARITY_HDR = "O = X_all + Y_all + Z_all"

"Dense ⟨Σ terms⟩ at t = 0 and after each of t spec layers, with deviation vectors εZv, εYv."
function kim_dense_terms(εZv, εYv, t, N, terms)
  g, ϕ = kim_spec_circuit(εZv, t, N; εY = εYv)
  L = kim_spec_L(N)
  ψ = DR.basis_state(N, kim_neel(N))
  val() = sum(DR.expect(ψ, P) for P in terms)
  out = [val()]
  for (k, (P, φ)) in enumerate(zip(g, ϕ))
    DR.rotate!(ψ, P, φ)
    k % L == 0 && push!(out, val())
  end
  return out
end

"""
§2: the parameter line (first header line) of every output file in `dir` has, for each
`k=v` in `tokens`, exactly one token starting with `k=`, and it is `k=v`. Returns one named
check per token.
"""
function check_param_tokens(dir, tokens)
  files = isdir(dir) ? filter(f -> endswith(f, ".txt"), readdir(dir)) : String[]
  lines = [split(first(eachline(joinpath(dir, f)))) for f in files]
  return Dict(begin
      k = first(split(t, '='; limit = 2)) * "="
      ok = !isempty(lines) && all(first(ts) == "#" && filter(startswith(k), ts) == [t] for ts in lines)
      ok || println("  $t not the only $k token of some parameter line in ", dir)
      "every parameter line has $t" => ok
    end for t in tokens)
end

