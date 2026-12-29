using Distributions

function gamma_boot(data::AbstractVector, nboots::Int64)
    n = length(data)
    ex = sum(data) / n
    var = sum((data .- ex).^2 ./ (n - 1))
    alpha = ex^2 / var
    beta = var / ex
    bss = [rand(Gamma(alpha, beta), n) for i = 1:nboots]
    return sum.(bss) 
end


function lognormal_boot(data::AbstractVector, nboots::Int64)
    n = length(data)
    ex = sum(log.(data)) / n
    var = sum((log.(data) .- ex).^2 ./ (n))
    bss = [(rand(LogNormal(ex, var), n)) for i = 1:nboots]
    return sum.(bss) 
end


function horowitz(data::AbstractVector, N, alpha)
    n = length(data)
    ex = sum(data) / n
    var = sum((data .- ex).^2 ./ (n - 1)) .* ((1 - n / N) / n) / (4 * ex)
    z = quantile(Normal(), alpha)
    return  [sqrt(ex) - (z * sqrt(var)), sqrt(ex) + (z * sqrt(var))]
end
