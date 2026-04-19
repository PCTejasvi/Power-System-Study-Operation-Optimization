using Symbolics
using Plots
@variables x[1]
#fx = -log(1-x[1]-x[2])-log(x[1])-log(x[2]) # Function [0.45 0.45] This function is senstive to initial point
#fx=100*(x[2]-x[1]^2)^2+(1-x[1])^2          #[-2 1]
#fx=x[1]^2+x[2]^2                           # [any point for convex function]
fx=x[1]^2-4x[1]+1                           #
fx=x[1]^4-2x[1]^3+2                         # [3 ,alpha=0.01]
x_list=[]
for i=1:length(x[:,1])
    push!(x_list,x[i],) # convert into dict
end

#H = Symbolics.hessian(fx, x_list);  # Obtain the Hessian matrix
G = Symbolics.gradient(fx,x_list);  # Obtain the jacobian

x_value=[-2]

# SUBSTITUTE THE KNOWN VALUE IN THE EQUATION

dict_var=[];
for k =1:length(x[:,1])
    B=(x[k],x_value[k,1]); #1=vspecified voltage
    push!(dict_var,B);
end
d_var=Dict(dict_var);
error=100

#H_eval=Matrix{}(undef, length(H[:,1]), length(H[1,:]))
G_eval=Matrix{}(undef, length(G[:,1]), length(G[1,:]))

learning_rate=0.076
error_old = 100000
while error>1e-8
    #global H_eval, G_eval, error, x_value, d_var, x_new
    global G_eval, error, x_value, d_var, x_new, learning_rate, error_old
# Evaluate the hessian at the given point   
    # for r=1:length(H[:,1])
    #     for c=1:length(H[1,:])
    #         #H_eval[r,c]=substitute(H[r,c],[x[1] => 0.85, x[2] => 0.05])
    #         H_eval[r,c]=substitute(H[r,c], d_var)
    #     end
    # end

#H_evaluated = H_func(1, 2)
    
    for c=1:length(G[:,1])
        G_eval[c,1]=substitute(G[c,1],d_var)
    end

    # H_eval= convert(Matrix{Num}, H_eval)
    G_eval= convert(Matrix{Num}, G_eval)
    # x_new=x_value-1*inv(H_eval)*G_eval
    x_new=x_value-learning_rate.*G_eval
    #display(H_eval)
    error=x_value-x_new
    error=sum(error.^2)
    x_value=x_new
    dict_var=[];
    for k =1:length(x[:,1])
        B=(x[k],x_new[k,1]); #1=vspecified voltage
        push!(dict_var,B);
    end
    d_var=Dict(dict_var);
    println("error is"," ",error," ", "value"," ", x_value[1] )
end


