# Measurements
#Bus      Voltage          Generation             Load        
#   Mag(pu) Ang(deg)   P (MW)   Q (MVAr)   P (MW)   Q (MVAr)

Measurements_data=[1   1.000    0.000   182.00       0.00     50.00      0.00 
  2  1.000   -1.059       0         0      170.00      0.00 
  3  1.000   -2.032       0         0      200.00      0.00 
  4  1.000    1.783     318.00    0.00      80.00      0.00];


Pin=(Measurements_data[:,4]-Measurements_data[:,6])./100;

Pin=Pin+0.001*Pin

std=0.001*Pin;

# Network data
B = [46.7230  -19.8413  -26.8817         0
  -19.8413   46.7230         0  -26.8817
  -26.8817         0   42.6050  -15.7233
    0  -26.8817  -15.7233   42.6050];

using JuMP
using HiGHS
model = Model(HiGHS.Optimizer)

@variable(model, theta[1:4])

@constraint(model,theta[1]==0.0)

# Build the equations
@objective(model, Min, sum(((Pin-B*theta)./std).^2));

print(model)

# Provide to the solver
optimize!(model)    #value.(theta)

THETA=zeros(4,1);

for k=1:4
    THETA[k,1]=rad2deg(value(theta[k]))
end

THETA-Measurements_data[:,3]

