using Symbolics
@variables x[1:2]
# Augumneted objective function
function obj(obj_fun, eq_con, ineq_con, objective)
    sum_obj=obj_fun
    if isempty(eq_con)==false
        for k=1:length(eq_con[:,1])
            sum_obj=sum_obj+p_eq[k]*eq_con[k]^2;
        end
    end

    if isempty(ineq_con)==false
        for k=1:length(ineq_con[:,1])
            sum_obj=sum_obj+p_ineq[k]*ineq_con[k]^2;
        end   
    end

    objective=sum_obj;
    return objective
end
#Define objective function
obj_fun=-x[1]x[2];                      # Objective functions
eq_con=[x[1]+2x[2]-4];                  # Equality constraints represented in f(x)=0
ineq_con=[];                            # Inequality constraints represented in f(x)<=0
@variables p_eq[1:length(eq_con)] p_ineq[1:length(ineq_con)]
objective=[];                            # Initialize the objective function
OB=obj(obj_fun, eq_con, ineq_con, objective); #Call the functions

# Variables in list format
function list_format(x,x_list) # Convert the variables into list format
    x_list=[];
    for k=1:length(x[:,1])
        push!(x_list,x[k]);
    end
    return x_list
end
x_list=[];
x_list=list_format(x,x_list);          # calling the vaiables into list
# Variables to dictioanry
function var_dict(x,x_value,d_var) # maps the variables into dictionary 
    dict_var=[];
    for k =1:length(x[:,1])
        B=(x[k],x_value[k,1]); #1=vspecified voltage
        push!(dict_var,B);
    end
    d_var=Dict(dict_var);
    return d_var
end
# Netwon method
function newton_method(OB,x_list, error_abs,x_new)
    fx=OB
    p_eq_value=500*ones(length(eq_con),1)
    d_var=[]
    x_value=[-5; 10]
    d_var=var_dict(x,x_value,d_var)
    error=20.0;
    p_eq_var=[]
    p_eq_var=var_dict(p_eq,p_eq_value,p_eq_var)
    iter=0
    
    while error >= 1e-4
        iter=iter+1
        fx=substitute(fx,p_eq_var)
        H = Symbolics.hessian(fx, x_list);  # Obtain the Hessian matrix
        G = Symbolics.gradient(fx,x_list);  # Obtain the jacobian
        H_eval=Matrix{}(undef, length(H[:,1]), length(H[1,:]))
        G_eval=Matrix{}(undef, length(G[:,1]), length(G[1,:]))

        for r=1:length(H[:,1])
            for c=1:length(H[1,:])
                H_eval[r,c]=substitute(H[r,c], d_var)
            end
        end

        for c=1:length(G[:,1])
            G_eval[c,1]=substitute(G[c,1],d_var)
        end

        H_eval= convert(Matrix{Num}, H_eval);
        G_eval= convert(Matrix{Num}, G_eval);

        x_new=x_value-1*inv(H_eval)*G_eval;

        error=substitute(eq_con, (x[1] => x_new[1,1], x[2] => x_new[2,1])); #Note that error need to be defined considering the constraints
        x_value=x_new
        d_var=var_dict(x,x_new,d_var)
        p_eq_value=(2).*p_eq_value
        println("Iteration"," ", iter," ", "Penalty:"," ",p_eq_value[1]/2 ," ", "Error is", " ", error[1])
        println("New values are as following:", " ", x_new[1],"", "&", " ", x_new[2])
        p_eq_var=var_dict(p_eq,p_eq_value,p_eq_var);
        fx=OB
        error=error[1]; # Error is in Vector format. 
        if isempty(ineq_con)==false
            #here update the penalty
        else
            println("No inequality constrainst available")
        end
    end
    return error, x_new
end

# Initilaize variables
x_new=[];
error_abs=[];
d_var=[];
p_eq_var=[];
# Call newton' function
error_abs,x_new=newton_method(OB,x_list, error_abs,x_new);
display(substitute(eq_con, (x[1] => x_new[1,1], x[2] => x_new[2,1])))
