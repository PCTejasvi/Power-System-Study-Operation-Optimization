using JuMP
using HiGHS
using Plots


# parameter initialization
p=0.25;
y=0.2;
lamda=0.0
error=100.0;
iter=0;
err=[];
# Loop Begines here

while error>1e-4
    global iter, y, lamda,error,p
    iter=iter+1;
    model1=Model(HiGHS.Optimizer)
    println(iter)
    @variable(model1,x);
    println("y=",y,"lamda=",lamda)
    @objective(model1,Min, x^2+y^2+lamda*(1*x+3*y-4)+(p/2)*(1*x+3*y-4)^2);
    optimize!(model1);
    aug_1=x^2+y^2+lamda*(1*x+3*y-4)+(p/2)*(1*x+3*y-4)^2;
    op1=value.(aug_1);
    x=value.(x)

    # objective 2
    model2=Model(HiGHS.Optimizer)
    @variable(model2,y)
    @objective(model2,Min, x^2+y^2+lamda*(1*x+3*y-4)+(p/2)*(1*x+3*y-4)^2)
    optimize!(model2)
    aug_2=x^2+y^2+lamda*(1*x+3*y-4)+(p/2)*(1*x+3*y-4)^2;
    op2=value.(aug_2);
    y=value.(y)

    # update the rule for lamda
    lamda=lamda+p*(1*x+3*y-4);
    error=abs(op1-op2);
    push!(err,error);
    println(error)
end
plot(err)