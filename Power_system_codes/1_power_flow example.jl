using XLSX
using Plots
# Extracting the excel sheet data
xf=XLSX.readxlsx("C:\\Users\\Tejasvi\\Desktop\\Julia_Prograamme\\network_data.xlsx")
xf_load=XLSX.readxlsx("C:\\Users\\Tejasvi\\Desktop\\Julia_Prograamme\\load_gen_data.xlsx")
sheet_name=XLSX.sheetnames(xf)
sheet_name_load=XLSX.sheetnames(xf_load)
sheet_dimension=XLSX.get_dimension(xf[1])
sheet_dimension_load=XLSX.get_dimension(xf_load[1])

data=xf[sheet_name[1]]
data=data[sheet_dimension]
typeof(data[1,1])

data_load=xf_load[sheet_name_load[1]]
data_load=data_load[sheet_dimension_load]

# Y matrix formulation
Y=zeros(Complex{Float64}, maximum(data[2:end,1:2]), maximum(data[2:end,1:2]))
for k=1:length(data[:,1]) # Diagonal Elements
    if k != 1
        Y[data[k,1],data[k,2]]=-1/(complex(data[k,3],data[k,4]));
        Y[data[k,2],data[k,1]]=-1/(complex(data[k,3],data[k,4]));
    end
end

for k=1:length(Y[:,1]) # Off diagonal elements
    Y[k,k]=-1*sum(Y[k,:])
end

for k=1:length(data[:,1]) # Shunt elements 
    if k !=1
        Y[data[k,1],data[k,1]]=Y[data[k,1],data[k,1]]+complex(0,(data[k,5]/2))
        Y[data[k,2],data[k,2]]=Y[data[k,2],data[k,2]]+complex(0,(data[k,5]/2))
    end
end

#Power flow 
using Symbolics
@variables v[1:(length(data_load[:,1])-1)] d[1:(length(data_load[:,1])-1)];
# finding the known and unknown variables
v_known=[];
v_unknown=[];
d_unknown=[];
d_known=[];
for k=1:length(data_load[:,1])
    global count, count_d
    if k!=1
        if data_load[k,2]=="Slack" || data_load[k,2] == "PV"
            push!(v_known,v[data_load[k,1]]);
        else
            push!(v_unknown,v[data_load[k,1]]);
        end
        if data_load[k,2]=="Slack"
            push!(d_known,d[data_load[k,1]]);
        else
            push!(d_unknown,d[data_load[k,1]]);
        end 
    end
end

## Implementing the power flow equations
q_inj=[];
p_inj=[];

for k=1:length(data_load[:,1])-1
    global sum_p, sum_q
    sum_p=0; sum_q=0;
    for n=1:length(data_load[:,1])-1
        sum_p=sum_p.+v[n]*[real(Y[k,n])*cos(d[k]-d[n])+imag(Y[k,n])*sin(d[k]-d[n])];
        sum_q=sum_q.+v[n]*[real(Y[k,n])*sin(d[k]-d[n])-imag(Y[k,n])*cos(d[k]-d[n])];
    end
    push!(p_inj,v[k]*sum_p);
    push!(q_inj,v[k]*sum_q);
end

# SUBSTITUTE THE KNOWN VALUE IN THE EQUATION
var_known=[v_known; d_known];
var_known_value=[1;1;0]; # substitue Vspecified and voltage angle
dict_known=[];
for k =1:length(var_known[:,1])
    B=(var_known[k],var_known_value[k,1]); #1=vspecified voltage
    push!(dict_known,B);
end
display(dict_known);
vknown_var=Dict(dict_known);

P_inj=[];
Q_inj=[];
for k=2:length(p_inj[:,1])
    if k ==2 # 2 Indicates here PV node
        push!(Q_inj, substitute(q_inj[k,1],vknown_var));
    else
        push!(P_inj, substitute(p_inj[k,1],vknown_var));
        push!(Q_inj, substitute(q_inj[k,1],vknown_var));
    end
end
pq_function=[P_inj;Q_inj];
Pi_constant=data_load[3:end,5]-data_load[3:end,3];
Qi_constant=data_load[3:end,6]-data_load[3:end,4];

pq_constant=[Pi_constant;Qi_constant]./100; # base value

# append the f(x)-c=0
f=[]
for k=1:length(pq_function[:,1]) 
    push!(f,pq_function[k,1] .- pq_constant[k,1]);
end

# variables names are v_unknown and d_unknown finding the Jacobian. The array format is not implemented

jacob=Matrix{Float64}(undef, 1, length([v_unknown; d_unknown])) # length of unkown variables
for k=1:length(f[:,1])
    global jacob   
    jacob_k=Symbolics.jacobian(f[k], [v_unknown; d_unknown]);
    jacob=[jacob; jacob_k];
end
jacob=jacob[2:end,:] # Look how to delete the rows and to catenate

# Here implement the newton-raphson method
## Prepare Dict to value
var_unknown=[v_unknown; d_unknown];
var_unknown_value=[ones(length(v_unknown),1);zeros(length(d_unknown),1)]; # substitue Vspecified and voltage angle
dict_unknown=[];
for k =1:length(var_unknown[:,1])
    B=(var_unknown[k],var_unknown_value[k,1]); #1=vspecified voltage
    push!(dict_unknown,B);
end
display(dict_unknown);
unknown_var=Dict(dict_unknown);

error_value=100
error_iter=0
error_t=[]
xnew=[]

while error_value>=1e-10
    error_iter=error_iter+1
    global error_value, var_unknown_value, var_unknown, unknown_var, error_iter, error_t, xnew
    jacob_points=substitute(jacob,unknown_var)
	
    residue_value=[]
	
    for k=1:length(f[:,1])
        residue=substitute(f[k][1],unknown_var)
        push!(residue_value,residue)
    end

	#display(jacob_points)
    delta_x=-1*inv(jacob_points)*reduce(vcat, residue_value) # check the residue data type
	
    x_new=var_unknown_value+delta_x
    error_value=maximum((x_new-var_unknown_value).^2)
    var_unknown_value=x_new
	
    # convert var_unknown to Dict form
    dict_unknown=[];
    for k =1:length(var_unknown[:,1])
        B=(var_unknown[k],var_unknown_value[k,1]); #1=vspecified voltage
        push!(dict_unknown,B);
    end
	
    unknown_var=Dict(dict_unknown);
    #display(unknown_var)
    push!(error_t,error_value)
	
end
display(unknown_var)
plot(error_t)