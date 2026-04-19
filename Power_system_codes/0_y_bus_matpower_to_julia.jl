baseMVA=100;
function mtx(file_name, start_row,end_row, mat_br,title_lines)

    f=open(file_name)
    lines = readlines(f)
    title_lines=lines[1,:]

    A_data=(lines[start_row:end_row,:])
    mat_br=[]

    for k=1:length(A_data[:,1])

        A_data_rw=[];
        A_data_rw=join(A_data[k,:], ", ") 
        A_data_rw=split(strip(A_data_rw))
    
        B=Array{Float64}(undef, 1, length(A_data_rw))

       for k=1:length(A_data_rw[:,1])
            if k != length(A_data_rw[:,1])
                B[1,k]=parse.(Float64, A_data_rw[k,1])
            else
                B[1,k]=parse.(Float64, chop(A_data_rw[k,1]))
            end
        end
        push!(mat_br,B)

    end
    mat_br = reduce(vcat, mat_br)  # If you have vector than convert matrix
    return mat_br,  title_lines
end
mat_br=[]
title_lines=[]
file_name="branch_IEEE14bus.txt"
mat_br,title_lines=mtx(file_name, 3,22, mat_br, title_lines)

title_lines=reduce(vcat, split(strip(join(title_lines, ","))));
nl = length(mat_br[:,1])
nb = maximum(mat_br[:,1:2])
BR_STATUS = findfirst(in(["status"]), title_lines)
BR_R =findfirst(in(["r"]), title_lines)
BR_X =findfirst(in(["x"]), title_lines)
BR_B =findfirst(in(["b"]), title_lines)
TAP =findfirst(in(["ratio"]), title_lines)
SHIFT =findfirst(in(["angle"]), title_lines)
stat = mat_br[:, BR_STATUS];                    #ones at in-service branches
Ys = stat ./ (complex.(mat_br[:, BR_R], mat_br[:, BR_X]));  #series admittance
Bc = stat .* mat_br[:, BR_B];                           #line charging susceptance
tap = ones(nl, 1);                              # default tap ratio = 1

function tapp(tap,TAP, mat_br)
    for k=1:length(tap[:,1])
        if mat_br[k,TAP] != 0.0
            tap[k,1] = mat_br[k,TAP]
        end
    end
    return tap
end

tap = tapp(tap,TAP, mat_br);
tap = tap .* exp.(im*pi/180 * mat_br[:, SHIFT]); #add phase shifters
Ytt = Ys + im.*Bc/2;
Yff = Ytt ./ (tap .* conj(tap));
Yft = - Ys ./ conj(tap);
Ytf = - Ys ./ tap;

mat_bus=[]
title_lines_bus=[]
file_name="bus_IEEE14bus.txt"
mat_bus,title_lines_bus=mtx(file_name, 3,16, mat_bus, title_lines_bus)

title_lines_bus=reduce(vcat, split(strip(join(title_lines_bus, ","))));
GS = findfirst(in(["Gs"]), title_lines_bus)
BS = findfirst(in(["Bs"]), title_lines_bus)

Ysh = (mat_bus[:, GS] .+ im * mat_bus[:, BS])./ baseMVA;

F_BUS = findfirst(in(["fbus"]), title_lines)
T_BUS = findfirst(in(["tbus"]), title_lines)
#build connection matrices
f = Int.(mat_br[:, F_BUS]);                           #list of "from" buses
t = Int.(mat_br[:, T_BUS]);                           #list of "to" buses

using SparseArrays
Cf = sparse(1:nl,f, ones(nl), nl, nb)
Ct = sparse(1:nl, t, ones(nl), nl, nb);      # connection matrix for line & to buses

i = Int.([1:nl; 1:nl])  # double set of row indices

#Yf = sparse(i, [f; t], [Yff; Yft], nl, nb) # This  had some problem for method matching error
# Yt = sparse(i, [f; t], [Ytf; Ytt], nl, nb)# This had some problem for method matching error

Yf=zeros(ComplexF64,nl,Int(nb));
Yt=zeros(ComplexF64,nl,Int(nb));

for k=1:length(i[:,1]) 
    global f, t, Yff, Yft, Ytf, Ytt,Yf,Yt
    ft=[f;t];
    Yff_tt=[Yff; Yft];
    Yf[i[k,1],ft[k,1]]=Yff_tt[k,1];

    Ytt_ff=[Ytf; Ytt];
    Yt[i[k,1],ft[k,1]]=Ytt_ff[k,1];
end

Yf=sparse(Yf);
Yt=sparse(Yt);

Ybus = Cf' * Yf + Ct' * Yt + sparse(1:nb, 1:nb, Ysh, nb, nb);  
Matrix(Ybus)

## DC Power Systen