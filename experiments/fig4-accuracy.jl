# Figure 4: true CUR error vs. the blind (root-scale) estimate.
#   Fig 4a (results/quality-exp6):            mname = "exp6",        m = n = 1000,  s_vec = 25:25:250,  initial_selection = "qr",    p = 5
#   Fig 4b (results/qualityp15-frankenstein): mname = "frankestain", m = n = 10000, s_vec = 50:100:1000, initial_selection = "first", p = 15
# Extra columns are sampled uniformly; 100 trials. Output: output/quality-<mname>-p<p>/.
using LinearAlgebra
using Plots
using Statistics
using MatrixDepot
using ProgressMeter
using InvertedIndices
using DelimitedFiles
using Random
using Bootstrap
using CSV, DataFrames

include(joinpath(@__DIR__, "..", "src", "tmi-cur-r.jl"))
#PARAMETERS-------------------------------------------------------------
m = 10000; n = 10000
s_vec = 50:100:1000 # target ranks
n_rlzns = 100
oversampling = 0
#-----------------------------------------------------------------------

bar = Progress(n_rlzns*length(s_vec); dt=0.1)
initial_selection = "first"
extra_selection = "uniform"
p =15
# build A
mname = "frankestain"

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
	alpha_alg = 3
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
elseif mname == "yuji"
    rankB = 30
	Left = qr(randn(m-1,rankB))
	U =Matrix(Left.Q)
	Right = qr(randn(n-1,rankB))
	V = Matrix(Right.Q)
	Sig = 2 .^ (-(1:rankB) ./ 6)
	Sig = Diagonal(Sig)
	B = U*Sig*V'
    B = B/norm(B)
    A = [B zeros(size(B,1)); zeros(1,size(B,2)) 1e7]
	sing_vals = svd(Matrix(A)).S
else
	A = matrixdepot(mname,m)
	sing_vals = svd(Matrix(A)).S
end

err_svd = zeros(n_rlzns,length(s_vec))
err_CUR = zeros(n_rlzns,length(s_vec))
tmiCURr = zeros(n_rlzns,length(s_vec))
ttmiCURr = zeros(n_rlzns,length(s_vec))

for it in 1:length(s_vec)
    target = s_vec[it]
    s = target 
    r = target + oversampling 


	# CUR approximation
        if initial_selection == "Sqr"
            Omega = randn(n,s)
            Y = A*Omega
            # pivoted QR on Y'  (MATLAB: [Qy,Ry,P] = qr(Y','vector'))
            F = qr(Y', Val(true))        # pivoted QR factorization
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
        elseif  initial_selection == "first"
            I = 1:r
            J=1:s
            R = A[I, :]
            Fr = qr(R')            
            C = A[:, J]
            Fc = qr(C)
        elseif initial_selection == "qr"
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
        end 
            U = A[I,J]
            E = qr(U) 
            ACUR = (C/E.R)*Matrix(E.Q)'*R;


    for rlzn in 1:n_rlzns
    		# compute actual and optimal error

    err_CUR[rlzn,it] = norm(A - ACUR)
    err_svd[rlzn,it] = sing_vals[target+1]
        if extra_selection == "uniform"
                remainingJ = setdiff(1:n, J)
                idx = randperm(length(remainingJ))[1:p]
                Jplus = remainingJ[idx] 
        elseif extra_selection == "prolungation"
                Jplus = pR[s+1:s+p]
        end
                Cplus = A[:,Jplus]
    	# compute error estimates
            (tmiCURr[rlzn,it], ttmiCURr[rlzn,it]) = tmicur_r(Cplus,C,I,Matrix(E.Q),E.R,m,s,p)

	    next!(bar)
    end
end


# Create output folder
folder = joinpath(joinpath(@__DIR__, "..", "output"), "quality-$(mname)-p$(p)")
mkpath(folder)

# Save parameters markdown file
open(joinpath(folder, "parameters.md"), "w") do f
    write(f, """
# Experiment Parameters

- **Matrix name**: $(mname)
- **Matrix size**: $(m) × $(n)
- **Target ranks (s_vec)**: $(collect(s_vec))
- **Number of trials**: $(n_rlzns)
- **Oversampling**: $(oversampling)
- **Initial selection**: $(initial_selection)
- **Extra selection**: $(extra_selection)
- **Extra columns (p)**: $(p)
""")
end
println("Saved parameters to $(folder)/parameters.md")

# Save results CSV
trial_labels = ["trial=$(r)" for r in 1:n_rlzns]

trial_labels = Symbol.("trial_" .* string.(1:n_rlzns))

all_data = DataFrame()
for (mat, varname) in zip(
        [err_svd, err_CUR, tmiCURr, ttmiCURr],  # add timeCUR only if it exists and has same shape
        ["errSVD", "errCUR", "tmiCURr", "ttmiCUR"]
    )

    @assert size(mat, 1) == n_rlzns "Unexpected rows for $varname: $(size(mat))"
    @assert size(mat, 2) == length(s_vec) "Unexpected columns for $varname: $(size(mat))"

    df = DataFrame(permutedims(mat), trial_labels)
    insertcols!(df, 1, :s => collect(s_vec))
    insertcols!(df, 1, :variable => fill(varname, length(s_vec)))
    append!(all_data, df)
end

CSV.write(joinpath(folder, "results.csv"), all_data)
println("Saved results to $(folder)/results.csv")

m_err_svd = mean(err_svd, dims=1)
m_err_CUR = mean(err_CUR, dims=1)
m_est_tmiCURr = mean(tmiCURr, dims=1)
# Plot LCO (always plot this)
pl = plot(s_vec, m_err_svd', yscale=:log10, label="Error SVD", legend=:bottomleft,color = "#a7b1ad", marker = (:square, 4),markerstrokewidth = 0,background_color = "#fdf6e3",foreground_color_axis = "#073642",foreground_color_text = "#073642")
plot!(s_vec, m_est_tmiCURr', label="tmiCURr",color = "#859900", marker = (:circle, 4),markerstrokewidth = 1,markercolor = "#fdf6e3",markerstrokecolor = "#859900")         
plot!(s_vec, m_err_CUR', label="Error CUR",linestyle=:dash,color = "#073642", marker = (:utriangle, 4),markerstrokewidth = 0)
display(pl)