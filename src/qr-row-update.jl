using LinearAlgebra

function qr_insert_row(Q::AbstractMatrix, R::AbstractMatrix, x::AbstractVector)
    m, n = size(R)

    # sanity check
    length(x) == n || throw(DimensionMismatch("Row length must match number of columns in R"))

    # Step 1: prepend row to R (same as MATLAB does internally)
    Rnew = [x'; R]   # (m+1) × n

    # Step 2: expand Q
    Qnew = zeros(eltype(Q), size(Q,1)+1, size(Q,2)+1)
    Qnew[1:end-1, 2:end] .= Q
    Qnew[end, 1] = 1

    # Step 3: apply Givens rotations to restore triangular structure
    for i in 1:min(size(Rnew,1)-1, n)
        a = Rnew[i, i]
        b = Rnew[i+1, i]

        if b != 0
            r = hypot(a, b)
            c = a / r
            s = -b / r

            G = [c -s; s c]

            # apply to R (rows)
            Rnew[i:i+1, i:end] = G * Rnew[i:i+1, i:end]

            # apply to Q (columns)
            Qnew[:, i:i+1] = Qnew[:, i:i+1] * G'
        end
    end

    return Qnew[:, 1:n], Rnew[1:n, :] # Need to truncate because you are adding a row to R and consequently a columns to Q
end

# For X matrix
function qr_insert_rows(Q, R, X)
    for i in 1:size(X,1)
        Q, R = qr_insert_row(Q, R, view(X, i, :))
    end
    return Q, R
end
