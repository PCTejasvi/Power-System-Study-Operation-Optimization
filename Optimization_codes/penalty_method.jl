using Symbolics
@variables x[1:2]

function obj(obj_fun, eq_con, ineq_con, objective) 
    sum_obj=obj_fun
    if isempty(eq_con)==false
        for k=1:length(eq_con[:,1])
            sum_obj=sum_obj+p_eq[k,1]*eq_con[k,1]^2;
        end
    end

    if isempty(ineq_con)==false
        for k=1:length(ineq_con[:,1])
            sum_obj=sum_obj+p_ineq[k,1]*ineq_con[k,1]^2;
        end   
    end

    objective=sum_obj;
    return objective
end

obj_fun=-x[1]x[2];                      # Objective functions
eq_con=[x[1]+2x[2]-4];                  # Equality constraints represented in f(x)=0
ineq_con=[];                            # Inequality constraints represented in f(x)<=0
p_eq= (2*100).*ones(length(eq_con),1);      # penalty parameters for equality constraints
p_ineq= (1).*ones(length(ineq_con),1);   # penalty parameters for inequality constraints 
objective=[];                            # Initialize the objective function
OB=obj(obj_fun, eq_con, ineq_con, objective); #Call the functions

function list_format(x,x_list) # Convert the variables into list format
    x_list=[];
    for k=1:length(x[:,1])
        push!(x_list,x[k]);
    end
    return x_list
end
x_list=[];
x_list=list_format(x,x_list);          # calling the vaiables into list

function var_dict(x,x_value,d_var) # maps the variables into dictionary 
    dict_var=[];
    for k =1:length(x[:,1])
        B=(x[k],x_value[k,1]); #1=vspecified voltage
        push!(dict_var,B);
    end
    d_var=Dict(dict_var);
    return d_var
end

function newton_method(OB,x_list, error_abs,x_new)
    fx=OB
    H = Symbolics.hessian(fx, x_list);  # Obtain the Hessian matrix
    G = Symbolics.gradient(fx,x_list);  # Obtain the jacobian
    H_eval=Matrix{}(undef, length(H[:,1]), length(H[1,:]))
    G_eval=Matrix{}(undef, length(G[:,1]), length(G[1,:]))
    d_var=[]
    x_value=[1; 1]
    d_var=var_dict(x,x_value,d_var)
    error=20;
    
    while error>1e-8
        for r=1:length(H[:,1])
            for c=1:length(H[1,:])
                H_eval[r,c]=substitute(H[r,c], d_var)
            end
        end

        for c=1:length(G[:,1])
            G_eval[c,1]=substitute(G[c,1],d_var)
        end

        H_eval= convert(Matrix{Num}, H_eval)
        G_eval= convert(Matrix{Num}, G_eval)

        x_new=x_value-1*inv(H_eval)*G_eval

        error=x_value-x_new
        error=sqrt(sum(error.^2))
        error_abs=error
        x_value=x_new
        d_var=var_dict(x,x_new,d_var)
        println("Error is", " ", error_abs)
        println("New values are as following:", " ", x_new[1],"", "&", "", x_new[2])
        #p_eq=(2).*p_eq
        #p_ineq=(2).*p_ineq
    end
    return error_abs, x_new
end


x_new=[];
error_abs=[];
d_var=[];
error, x_new=newton_method(OB,x_list, error_abs,x_new)
#display(x_new)
substitute(eq_con, (x[1] => x_new[1,1], x[2] => x_new[2,1]))
