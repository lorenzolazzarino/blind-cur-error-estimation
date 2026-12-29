# Figure 6a and Tables 1-2: bootstrap and Gaussian (Horvitz-Thompson) 95% intervals
# for the 10000 x 10000 Chan matrix.
#   Fig 6a (results/intervals): s_vec = 50:100:1000, n_rlzns = 1,   p = 10
#   Tables 1-2:                 s_vec = 50:50:500,   n_rlzns = 500, p in (5, 10, 15, 20, 25, 30), one run per p;
#                               the coverage percentages printed at the end are the table entries.
# Output: output/bs-data-<k>/.
using LinearAlgebra
using Plots
using Statistics
using MatrixDepot
using ProgressMeter
using InvertedIndices
using DelimitedFiles
using Random
using Bootstrap

include(joinpath(@__DIR__, "..", "src", "tmi-cur-r.jl"))
include(joinpath(@__DIR__, "..", "src", "gamma_boot.jl"))
#PARAMETERS-------------------------------------------------------------
m = 10000; n = 10000
s_vec = 50:100:1000 # target ranks
n_rlzns = 1 
oversampling = 0
#-----------------------------------------------------------------------

bar = Progress(n_rlzns*length(s_vec); dt=0.1)
p = 10 
# build A
mname = "chan"# "exp6"
Random.seed!(1231)

 if mname == "exp6"
	Left = qr(randn(m,m))
	U =Matrix(Left.Q)
	Right = qr(randn(n,n))
	V = Matrix(Right.Q)
	Sig = 2 .^ (-(1:min(m,n)) ./ 6)
	Sig = Diagonal(Sig)
	Sig[1:m,m+1:n] .= 0
	A = U*Sig*V'
	sing_vals = diag(Sig)
elseif mname == "alg"
	Left = qr(randn(m,m))
	U =Matrix(Left.Q)
	Right = qr(randn(n,n))
	V = Matrix(Right.Q)
	k = min(m, n)
	alpha_alg = 2.5
	Sig = 1.0 ./ (1:k).^alpha_alg
	Sig = Diagonal(Sig)
	Sig[1:m,m+1:n] .= 0
	A = U*Sig*V'
	sing_vals = diag(Sig)
elseif mname == "chan"
	c2=1
	c=1
	C = zeros(n,n) 
       	C[1,1] = 1
       	for i in 2:n
       		C[i,i] = c2^(i-1)
       	end
	A = C * Matrix(-c*UpperTriangular(ones(n,n))+ (c+1)*I)
	sing_vals = svd(Matrix(A)).S
elseif mname == "frankestain"
	A1 = matrixdepot("cauchy",2500)
	A2 = matrixdepot("golub",2500)
	A3 = matrixdepot("randcorr",2500)
	A4 = matrixdepot("hilb",2500)
    f = size(A1, 1)
A = zeros(eltype(A1), 4*f, 4*f)

A[1:f, 1:f] = A1
A[f+1:2*f, f+1:2*f] = A2
A[2*f+1:3*f, 2*f+1:3*f] = A3
A[3*f+1:4*f, 3*f+1:4*f] = A4
	sing_vals = svd(Matrix(A)).S
elseif mname == "diag-bad"
A = Diagonal(10.0 .^ (floor.(rand(n)) .* 10 .- 20))
	sing_vals = svd(Matrix(A)).S
else
	A = matrixdepot(mname,m)
	sing_vals = svd(Matrix(A)).S
end

col_norms = zeros(p)
bs = Matrix{Any}(undef,n_rlzns, length(s_vec))  # initialize properly
bci = Matrix{Any}(undef,n_rlzns, length(s_vec))
# bs_g = Matrix{Any}(undef,n_rlzns, length(s_vec))  # initialize properly
bci_g = Matrix{Any}(undef,n_rlzns, length(s_vec))
err_svd = zeros(length(s_vec))
err_CUR = zeros(length(s_vec))
timeCUR = zeros(n_rlzns,length(s_vec))
tmiCURr = zeros(n_rlzns,length(s_vec))
ttmiCURr = zeros(n_rlzns,length(s_vec))

for it in 1:length(s_vec)
    target = s_vec[it]
    s = target 
    r = target + oversampling 
	
    # CUR approximation CPQR
            # pivoted QR on Y'  (MATLAB: [Qy,Ry,P] = qr(Y','vector'))
            F = qr(A', Val(true))        # pivoted QR factorization
            P = F.p                     # permutation vector (1-based)
            I = P[1:r]                  # first s pivot indices (same as MATLAB's P(1:s))
            
            # R = A(I,:)
            R = A[I, :]
            Fr = qr(R')            
            # ---------- column skeletons ----------
            # [~,~,P] = qr(R,'vector')  -> pivoted QR on R (select important columns)
            G = qr(R, Val(true))
            pR = G.p
            J = pR[1:s]                 # selected column indices from R (MATLAB's J)
            # C = A(:,J)
            C = A[:, J]
            Fc = qr(C)
            U = A[I,J]
            E = qr(U) 
            ACUR = (C/E.R)*Matrix(E.Q)'*R;

		# compute actual and optimal error
	        err_CUR[it] = norm(A - ACUR)
	        err_svd[it] = sing_vals[target+1]

    for rlzn in 1:n_rlzns



            remainingJ = setdiff(1:n, J)
            idx = randperm(length(remainingJ))[1:p]
            Jplus = remainingJ[idx] 
            Cplus = A[:,Jplus]
            
                Est_CURr = (C[Not(I),:]/E.R)*Matrix(E.Q)'*Cplus[I,:]
                residual_col_norms = sqrt((m-s))*[norm((Cplus[Not(I),:] - Est_CURr)[:, j]) for j in 1:p]
                # consider column norm squared here
                bs[rlzn,it] = bootstrap(mean, residual_col_norms.^2, BasicSampling(1000)) #std
                bci[rlzn,it] = confint(bs[rlzn,it], BCaConfInt(0.95))
                # bs_g[rlzn,it] = gamma_boot(residual_col_norms.^2 / p, 1000) #std
                 bci_g[rlzn,it] = horowitz(residual_col_norms.^2, m - s, 0.975)#sqrt.(quantile(bs_g[rlzn,it], [0.25, 0.975]))
        # compute error estimates
            (tmiCURr[rlzn,it], ttmiCURr[rlzn,it]) = tmicur_r(Cplus,C,I,Matrix(E.Q),E.R,m,s,p)


	next!(bar)
    end
end

outside_ci_pct = zeros(length(s_vec))

for it in eachindex(s_vec)
    outside = 0
    point = err_CUR[it]

    for rlzn in 1:n_rlzns
        _, lower, upper = bci[rlzn,it][1]
        # added squareroot transform at the end
        if point < (lower)^(1/2) || point> (upper)^(1/2)
            outside += 1
        end
    end
      outside_ci_pct[it] = outside / n_rlzns *100 
end
println("target rank:", s_vec)
println("percentage:", 100 .- outside_ci_pct)

outside_ci_pct_g = zeros(length(s_vec))
for it in eachindex(s_vec)
    outside = 0
    point = err_CUR[it]

    for rlzn in 1:n_rlzns
        lower, upper = bci_g[rlzn,it]
        # added squareroot transform at the end
        if point < (lower) || point> (upper)
            outside += 1
        end
    end
      outside_ci_pct_g[it] = outside / n_rlzns *100 
end
println("target rank:", s_vec)
println("percentage:", 100 .- outside_ci_pct_g)

# ── Save results ─────────────────────────────────────────────────────────────
# Find next folder number
cd(mkpath(joinpath(@__DIR__, "..", "output")))
existing = filter(d -> isdir(d) && occursin(r"^bs-data-\d+$", d), readdir("."))
next_num = isempty(existing) ? 1 : maximum(parse(Int, match(r"\d+", d).match) for d in existing) + 1
folder = "bs-data-$next_num"
mkpath(folder)

s_vec_arr = collect(s_vec)
rlzn_labels = ["rlzn_$i" for i in 1:n_rlzns]
s_labels    = ["s=$(s)" for s in s_vec_arr]

# tmiCURr: rows = realizations, cols = s_vec values
open(joinpath(folder, "tmiCURr.csv"), "w") do f
    println(f, "rlzn," * join(s_labels, ","))
    for i in 1:n_rlzns
        println(f, "rlzn_$i," * join(tmiCURr[i, :], ","))
    end
end

# err_CUR: single row, one value per s
open(joinpath(folder, "err_CUR.csv"), "w") do f
    println(f, join(s_labels, ","))
    println(f, join(err_CUR, ","))
end

# bs_samples: 1000 bootstrap draws × s values
open(joinpath(folder, "bs_samples_$p.csv"), "w") do f
    println(f, join(s_labels, ","))
    n_samples = length(bs[1].t1)
    for i in 1:n_samples
        println(f, join([bs[it].t1[i] for it in 1:length(s_vec_arr)], ","))
    end
end

# bs_t0: original statistic for each s value
open(joinpath(folder, "bs_t0_$p.csv"), "w") do f
    println(f, join(s_labels, ","))
    println(f, join([bs[it].t0[1] for it in 1:length(s_vec_arr)], ","))
end

# bci: (estimate, lower, upper) for each s value
open(joinpath(folder, "bci_$p.csv"), "w") do f
    println(f, "s,estimate,lower,upper")
    for it in 1:length(s_vec_arr)
        est, lo, hi = bci[it][1]
        println(f, "$(s_vec_arr[it]),$est,$lo,$hi")
    end
end

# Gaussian (Horvitz-Thompson) interval, already on the Frobenius scale
open(joinpath(folder, "bci_gaussian_$p.csv"), "w") do f
    println(f, "s,lower,upper")
    for it in 1:length(s_vec_arr)
        lo, hi = bci_g[it]
        println(f, "$(s_vec_arr[it]),$lo,$hi")
    end
end

# Percentage of points falling out of ci
open(joinpath(folder, "outside_ci_pct_$p.csv"), "w") do f
      println(f, "s,percent_outside")
      for it in eachindex(s_vec)
          println(f, "$(s_vec[it]),$(outside_ci_pct[it])")
      end
  end
println("Saved to $folder")
