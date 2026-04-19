##################### Current based state estimation #############
#C:\\Users\\Tejasvi\\Desktop\\FDP

using JuMP
using HiGHS

#             Frm  To  R  X
network_data = [ 1 2 1.1  0.56;
                 2 3 0.9  0.8;
				 3 4 1.3  0.65]
#  AT    P(KW)    Q(KVAR)
load = [2 100 80;
        3 120  90;
		4  80  65]
		
voltage = 11*ones(4,1)+0*im*ones(4,1) #KV 

voltage_previous = 11*ones(4,1)+0*im*ones(4,1) #KV 

h_matrix_real = [ 1 -1 0
                  0  1 -1
				  0  0  1]
			
h_matrix_img = [ 1 -1 0
                 0  1 -1
				 0  0  1]
			
function se(h_matrix_real, h_matrix_img, injected_current)
model = Model(HiGHS.Optimizer)

@variable(model, br_real[1:3])
@variable(model, br_imag[1:3])


obj_real =  sum((real(injected_current)-h_matrix_real*br_real).^2)
obj_imag =  sum((imag(injected_current)-h_matrix_img*br_imag).^2)

@objective(model, Min,obj_real+obj_imag);

optimize!(model)

br_real = value.(br_real)
br_imag = value.(br_imag)

return br_real, br_imag
end

iter = 0
error_max = 100



function se_algo(iter, error_max, voltage, voltage_previous)
   error_store = []
	while error_max >= 1e-6
		iter = iter + 1
		injected_current = []
		#Convert the power measurements to curent measurements
		for k = 1:3
			injected_current_calc = complex(load[k,2],load[k,3])/voltage[load[k,1]]
			push!(injected_current, injected_current_calc)
		end
        
		# Solve the optimization problem
		br_real, br_imag = se(h_matrix_real, h_matrix_img, injected_current)
 
        # Forward seep the voltage
		for k = 1:3
			voltage[k+1] = voltage[k] - (complex(br_real[k], br_imag[k])* complex(network_data[k,3],network_data[k,4]))/1000
		end 
		
		# Calculate the error
		error_max = maximum([(real(voltage)-real(voltage_previous)).^2; (imag(voltage)-imag(voltage_previous)).^2])

		voltage_previous = voltage
		
		# Push the error to storage
        push!(error_store, error_max)
		println("Error is at iteration::",iter, "and error max is ::", error_max)
	
	end
	return voltage, error_max, error_store, iter
end
# Call SE algorithm
voltage, error_max, error_store, iter = se_algo(iter, error_max, voltage, voltage_previous)