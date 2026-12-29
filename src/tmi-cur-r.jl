using InvertedIndices
function tmicur_r(Cplus, C,I,Qu,Ru,m,s,p)

	tmiCURr = 0
	ttmiCURr = 0
		
        # take-more-in CUR-right
		ttmiCURr = @elapsed begin
        Est_CURr = (C[Not(I),:]/Ru)*Qu'*Cplus[I,:]
        tmiCURr = sqrt((m-s)/p)*norm(Cplus[Not(I),:] - Est_CURr)

		end
        
    return (tmiCURr, ttmiCURr)
end
