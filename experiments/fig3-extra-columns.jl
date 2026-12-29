# Figure 3: variance of the estimator as the number of extra columns p and the
# number of rows m grow. main(0) -> Fig 3a (fixed rank), main(1) -> Fig 3b (rank increasing with m).
# Output: output/extra-col-<fixed-rank|increase-rank>.csv (rows: p, columns: m).
using LinearAlgebra
using Plots
using Statistics
using MatrixDepot
using ProgressMeter
using InvertedIndices
using DelimitedFiles
using Random
using Bootstrap
using DelimitedFiles

include(joinpath(@__DIR__, "..", "src", "tmi-cur-r.jl"))
include(joinpath(@__DIR__, "..", "src", "qr-row-update.jl"))


function main(increase_rank)
#PARAMETERS-------------------------------------------------------------
m_initial = 20
n = 10240
n_rlzns = 100
matrix_rank = 15
target = 10
oversampling = 0
m_vals = m_initial .* (2 .^ (0:9))
p_vals = 2 .^ (0:9)
#-----------------------------------------------------------------------

bar = Progress(n_rlzns*length(m_vals)*length(p_vals); dt=0.1)

#Initialize ------------------------------------------------------------
tmiCURr = zeros(n_rlzns)
ttmiCURr = zeros(n_rlzns)
variance = zeros(length(p_vals), length(m_vals))

# initial A

# Left singular vectors via thin QR
Left = qr(randn(m_initial,matrix_rank))
        U =Matrix(Left.Q)[:,1:matrix_rank]
        Ru = Left.R[1:matrix_rank,:]
        # Right singular vectors via thin QR
	    Right = qr(randn(n,matrix_rank))
        V = Matrix(Right.Q)[:,1:matrix_rank]
        # Exponentially decaying singular values
	    #Sig = 2 .^ (-(1:matrix_rank) ./ 6)
        Sig = (1:matrix_rank).^(-2.5)
	    Sig = Diagonal(Sig)
        A = U*Sig*V'
#-----------------------------------------------------------------------

for (mindex, m) in enumerate(m_vals) # 20 to 10240

    # Form matrix A that is m x n
    
    if m != m_initial
        # Update A, via update of G --> update of U

        # increase size
        Gadd = randn(m-m_vals[mindex-1],matrix_rank)
        (U,Ru) = qr_insert_rows(U,Ru,Gadd)

        # if wanted increase rank with size
            if increase_rank == 1
                matrix_rank = 2*matrix_rank  

                U_new = randn(size(U,1), matrix_rank - size(U,2))
                U_new -= U * (U' * U_new)
                U_new = Matrix(qr(U_new).Q)
                U = [U U_new[:,1:(matrix_rank - size(U,2))]]
                Ru = qr(U).R

                V_new = randn(size(V,1), matrix_rank - size(V,2))
                V_new -= V * (V' * V_new)
                V_new = Matrix(qr(V_new).Q)
                V = [V V_new[:,1:(matrix_rank - size(V,2))]]
                # Exponentially decaying singular values
	            #Sig = 2 .^ (-(1:matrix_rank) ./ 6)
                Sig = (1:matrix_rank).^(-2.5)
	            Sig = Diagonal(Sig)
            end
	    
            A = U*Sig*V'
    end
                s = target 
                r = target + oversampling 
        
        	# CUR approximation
                    F = qr(A', Val(true))        # pivoted QR factorization
                    P = F.p                     # permutation vector (1-based)
                    I = P[1:r]                  # first s pivot indices (same as MATLAB's P(1:s))
                    
                    R = A[I, :]
                    # ---------- column skeletons ----------
                    G = qr(R, Val(true))
                    pR = G.p
                    J = pR[1:s]                 # selected column indices from R (MATLAB's J)
                    C = A[:, J]
    
                    Core = A[I,J]
                    E = qr(Core) 

    for (pindex, p) in enumerate(p_vals)          # 1 to 512

        # for each size of extra columns compute n_rlzns trials for the estimator
        for rlzn in 1:n_rlzns
        
                    # Take in extra indices
                    remainingJ = setdiff(1:n, J)
                    idx = randperm(length(remainingJ))[1:p]
                    Jplus = remainingJ[idx] 
                    Cplus = A[:,Jplus]
        	
            # compute error estimates
                (tmiCURr[rlzn], ttmiCURr[rlzn]) = tmicur_r(Cplus,C,I,Matrix(E.Q),E.R,m,s,p)
        	next!(bar)
        
        end
        # Store the variance here:
        variance[pindex, mindex] = var(tmiCURr)
    end
end

# entry (i,j) = variance of tmi at p = p_vals[i], m = m_vals[j]
mkpath(joinpath(@__DIR__, "..", "output"))
outfile = joinpath(joinpath(@__DIR__, "..", "output"), increase_rank == 1 ? "extra-col-increase-rank.csv" : "extra-col-fixed-rank.csv")
open(outfile, "w") do io
    # --- Header row (m values) ---
    write(io, "p|m")
    writedlm(io, reshape(m_vals, 1, :), ',')

    # --- Data rows ---
    for i in eachindex(p_vals)
        write(io, string(p_vals[i]) * ",")
        writedlm(io, reshape(variance[i, :], 1, :), ',')
    end
end

p = heatmap(
    m_vals,
    p_vals,
    variance;
    color = :viridis,  # good perceptual map; we’ll tweak below if needed
    colorbar = true,
    xlabel = "m",
    ylabel = "p",
    background_color = "#fdf6e3",
    foreground_color_axis = "#073642",
    foreground_color_text = "#073642",
    aspect_ratio = :equal   # makes the plot square with equidistant cells
)

display(p)
end

main(0)
