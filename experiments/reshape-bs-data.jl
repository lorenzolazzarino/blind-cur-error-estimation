# preprocess.jl  –  run once before compiling the .tex file
#                   (or automatically via shell-escape \write18{julia preprocess.jl})
#
# Reads:
#   csv-paper/bs-chan-10000-10/tmiCURr.csv   (wide: rlzn × s-values)
#   csv-paper/bs-chan-10000-10/err_CUR.csv   (wide: 1 row × s-values)
#   csv-paper/bs-chan-10000-10/bci.csv       (long: s, estimate, lower, upper — used as-is)
#
# Writes into the same folder:
#   tmi_all.csv    –  s, value   (all realisations, for faded scatter)
#   tmi_first.csv  –  s, value   (rlzn_1 only, for line + opaque scatter)
#   err_cur.csv    –  s, value   (transposed err_CUR row)

using CSV
using DataFrames

# ── Folder ────────────────────────────────────────────────────────────────────
folder = isempty(ARGS) ? "bs-data-1" : ARGS[1]   # usage: julia reshape-bs-data.jl <bs-data folder>

# ── Read tmiCURr (wide) ───────────────────────────────────────────────────────
tmiCURr_df = CSV.read(joinpath(folder, "tmiCURr.csv"), DataFrame)

# Identify s-value columns (everything except the "rlzn" column)
s_cols = setdiff(names(tmiCURr_df), ["rlzn"])
s_vals = [parse(Int, split(c, "=")[2]) for c in s_cols]

# tmi_all.csv: melt all realisations into long format
tmi_all = DataFrame(s = Int[], value = Float64[])
for row in eachrow(tmiCURr_df)
    for (col, s) in zip(s_cols, s_vals)
        push!(tmi_all, (s, row[col]))
    end
end
CSV.write(joinpath(folder, "tmi_all.csv"), tmi_all)

# tmi_first.csv: first realisation only
tmi_first = DataFrame(
    s     = s_vals,
    value = [tmiCURr_df[1, col] for col in s_cols]
)
CSV.write(joinpath(folder, "tmi_first.csv"), tmi_first)

# ── Read err_CUR (wide, one row) ─────────────────────────────────────────────
err_CUR_df = CSV.read(joinpath(folder, "err_CUR.csv"), DataFrame)

err_cur = DataFrame(
    s     = s_vals,
    value = [err_CUR_df[1, col] for col in s_cols]
)
CSV.write(joinpath(folder, "err_cur.csv"), err_cur)

println("Preprocessing done. Files written to: $folder")