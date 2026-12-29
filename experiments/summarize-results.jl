using CSV
using DataFrames
using Statistics

# Average results.csv over trials into summary.csv (the file plotted in the paper).
# Usage: julia summarize-results.jl <folder containing results.csv>
folder = isempty(ARGS) ? "." : ARGS[1]
df = CSV.read(joinpath(folder, "results.csv"), DataFrame)

trialcols = filter(c -> startswith(String(c), "trial"), names(df))

if length(trialcols) == 1
    df.value = df[!, trialcols[1]]
else
    df.value = [mean(skipmissing(collect(row))) for row in eachrow(df[:, trialcols])]
end

df = filter(:variable => v -> v in ["errSVD", "errCUR", "LRO", "tmiCURr"], df)

out = unstack(df, :s, :variable, :value)
rename!(out, :s => :s_vec)
sort!(out, :s_vec)

CSV.write(joinpath(folder, "summary.csv"), out)