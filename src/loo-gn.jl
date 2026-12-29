#= EXPERIMENTS FOR LPO AND LTO FOR GN ERROR ESTIMATION =#
# function computing the error estimates for GN based on the leave one out

function loogn(Rh,Qh,Romega,s,r,m)

	Glpo = 0
	Glto = 0

	LCO = 0
	LPO = 0
	LTO = 0
	timeLCO = 0
	timeLPO = 0
	timeLTO = 0
		
        if s == r
	
		t_prep = @elapsed begin
		Hinv = Rh\(Qh')
		end
		
		# LEAVE-PAIR-OUT
		t_LPO = @elapsed begin
		Glpo = (Hinv).^(-1) 
		LPO = norm(Glpo) / (r)
		end
		timeLPO += t_LPO +t_prep


		# LEAVE-TWIN-OUT
		t_LTO = @elapsed begin
		Glto = Diagonal(diag(Hinv).^(-1))
		LTO = norm(Glto) / (sqrt(r))
		end
		timeLTO += t_LTO +t_prep


		# LEAVE-COLUMN-OUT
		t_LCO = @elapsed begin
		diagHinv = Diagonal(diag(inv(Rh)/(Rh')).^(-1))
		LCO = sqrt((m)/(r))*norm(((Romega/Rh)/(Rh')) * diagHinv)
		end
		timeLCO += t_LCO
	else

		# LEAVE-COLUMN-OUT
		t_LCO = @elapsed begin
		diagHinv = Diagonal(diag(inv(Rh)/(Rh')).^(-1))
		LCO = sqrt((m)/(r))*norm(((Romega/Rh)/(Rh')) * diagHinv)
		end
		timeLCO += t_LCO

	end

	return (LCO, timeLCO, LTO, timeLTO, LPO, timeLPO)
end

