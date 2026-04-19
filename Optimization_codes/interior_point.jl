# min f(x) s.t. g(x)<=0; h(x)=0; 
# min f(x)-u*ln(-g(x))  s.t. h(x)=0 where u=1/t
# L(x,lambda)=f(x)-u*ln(-g(x))+lambda*h(x)
# KKT conditions:  dL(x, lambda)=0; h(x)=0
# Now solve KKT condtions using the newtons methods 

# Construct the barrier function for inequality constraints
function BF(obj_fun,ineq_con,t,fx)
    if isempty(ineq_con)==false
        gx=0; # Intializing the empty matrix and check
        for k=1:length(ineq_con[:,1])
            gx=gx+log((-1).*ineq_con[k,1])
        end
        gx=(1/t)*gx
        fx=obj_fun+gx
        return fx
    else
        fx=obj_fun
        return fx
    end
    fx=obj_fun+gx
    return fx
end

# construct the Agumented langrangian Function
function ALF(fx,eq_con,lambda, alf)
    if isempty(eq_con[:,1])==false 
        # @variables lambda[1:length(eq_con[:,1])]
        hx=0;
        for  k=1:length(eq_con[:,1]) 
            hx=hx+lambda[k]*eq_con[k,1]
        end
        alf=fx+hx
        return alf
    else
        alf=fx
        # lambda=[]
        return alf
    end
end

function list_format(x,x_list) # Convert the variables into list format
    x_list=[];
    for k=1:length(x[:,1])
        push!(x_list,x[k]);
    end
    return x_list
end

# KKT conditions
#here the gradient with respect
function  KKT(alf,eq_con, x,lambda, set_equations)
    if isempty(eq_con[:,1])==false
        x=[x;lambda]
    else
        x=x
    end
    x_list=[];
    x_list=list_format(x,x_list); # Call the lit functions
    df=Symbolics.gradient(alf,x_list);
    gradient_eq=[];
    for k=1:length(df[:,1])
        push!(gradient_eq, df[k]);
    end
    if isempty(eq_con)==false
        gd_eq_con=[]
        for k=1:length(eq_con[:,1])
            push!(gd_eq_con, eq_con[k,1]);
        end
        set_equations=vcat(gradient_eq,gd_eq_con)
        return set_equations
    else
        set_equations=gradient_eq
        return set_equations
    end
end

# Dict funtions
function VAR_DICT(x,x_value,d_var) # maps the variables into dictionary 
    dict_var=[];
    for k =1:length(x[:,1])
        B=(x[k],x_value[k,1]); #1=vspecified voltage
        push!(dict_var,B);
    end
    d_var=Dict(dict_var);
    return d_var
end

# Newtons method {Better to solve using the newtons metthod for unconstrained minimization...
#  this is can be modified from earlier code}
function NLP_SOLVE(set_equations,x_list,x_value, error,tol,tp, x_new,tparam)
    d_var=[]
    d_var=VAR_DICT(x_list,x_value,d_var)
    iter=0
    while error >= tol
        for k=1:length(set_equations[:,1])
            set_equations[k,1]=substitute(set_equations[k,1], [t => tp])
        end
        jacob=Symbolics.jacobian(set_equations, x_list);
        iter=iter+1
        jacob_points=substitute(jacob,d_var)
        residue_value=[]
        for k=1:length(set_equations[:,1])
            residue=substitute(set_equations[k],d_var) #residue should be calculated in orignal equation
            push!(residue_value,residue)
        end
        delta_x=-1*inv(jacob_points)*reduce(vcat, residue_value) # check the residue data type
        x_new=x_value+delta_x
        error=sum((x_value-x_new).^2)
        error=error[1]
        x_value=x_new
        d_var=[]
        d_var=VAR_DICT(x_list,x_value,d_var)
        println("Iteration", " ",iter," ", "Error:"," ", error)
       #Update parameter 
       tp=2*tp
       println("parameter is", " ", tp)
    end
    tparam=tp
    return error, x_new, tparam
end
### Below this all functions are called
using Symbolics
@variables x[1:2]                              # define variables
# Provide the input data 
obj_fun=x[1]^2+3x[2]*x[1];                                      #x[1]^2+3x[2]*x[1]
eq_con=[x[1]^2+x[2]-4, x[1]x[2]-1];                                  # h(x)=0 
ineq_con=[-x[1], -x[2]];                                # g(x)<=0    x>=0
bounded_con=[];                             # lb<=x<=ub
@variables t                                       # parameter t
fx=[];
fx=BF(obj_fun,ineq_con,t,fx)                # Call barrier functions
alf=[];
@variables lambda[1:length(eq_con)]
alf=ALF(fx,eq_con,lambda,alf)        # Call Agumented langrangian function
x_list=[]
if isempty(eq_con)==false
    x=vcat(x,lambda)
    x_list=list_format(x,x_list)                # Call list function
else
    x_list=list_format(x,x_list)
end
set_equations=[];
set_equations=KKT(alf,eq_con, x,lambda, set_equations)
set_equations=unique(set_equations)         # Equations are repetated this step need to be verified
display(set_equations) #Call KKT function
d_var=[];
x_value=[100,1000,1000,1000]; # [Initialize: x lambda(number of lamda is equal to number of equations)
d_var=VAR_DICT(x_list,x_value,d_var)
error=100;
tol=1e-8
x_new=[];
tp=1000000
tparam=[]
error,x_new,tparam=NLP_SOLVE(set_equations,x_list,x_value, error,tol,tp, x_new,tparam);
println("  ")
println("Decision variables are")
display(x_new)






















