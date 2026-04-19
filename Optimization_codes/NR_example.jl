using Symbolics
# Solving set of non-linear equation using Newtons method
@variables x[1:2]
f1=x[1]^2+x[1]*x[2]-10
f2=x[2]+3*x[1]*x[2]^2-57

# Get the Jacobian
jacob=Symbolics.jacobian([f1, f2], x[1:2])

# Initialize the variables
x_value=[2.1, 6]
error_value=100#1, 0.5, 0.4
error_iter=0
error_t=[]
container = [2.1 6]

# Define the functions to solve the variables
while error_value>=1e-4
	global container
    error_iter=error_iter+1
    global x_value, error_value, error_iter, error_t
    jacob_points=(substitute.((jacob),(Dict(x[1] => x_value[1], x[2] => x_value[2]),)))
    residue_value=[substitute.((f1),(Dict(x[1] => x_value[1], x[2] => x_value[2]),)), substitute.((f2),(Dict(x[1] => x_value[1], x[2] => x_value[2]),))]
    residue_value=Symbolics.value.(residue_value)
    residue_value=collect(Iterators.flatten(residue_value))
    delta_x=-1*inv(jacob_points)*residue_value
    x_new=x_value+0.4*delta_x
    error_value=maximum((x_new-x_value).^2)
    x_value=x_new
    push!(error_t,error_value)
	container = vcat(container, transpose(vec(x_value)))
    println("Iteration number is"," ", error_iter," ", "the values are"," ", x_value[1]," ", x_value[2])
end
