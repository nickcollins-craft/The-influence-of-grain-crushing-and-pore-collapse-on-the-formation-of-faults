#This is a code to create the bifurcation matrix

using TensorOperations
using SymEngine
include("dilation_material_parameters.jl")

# Define the symbolic variabls for manipulation
r = symbols(:r)
θ = symbols(:θ)
z = symbols(:z)
x = [r θ z]
n_r = symbols(:n_r)
n_θ = symbols(:n_θ)
n_z = symbols(:n_z)
n = [n_r n_θ n_z]
t = symbols(:t)
s = symbols(:s)
Λ = symbols(:Λ)
fake_s = symbols(:fake_s)
fake_Λ = symbols(:fake_Λ)
Irot = symbols(:Irot)
U = [symbols("U_$i") for i in 1:ndim]
if ndim == 2
    Ω_c = symbols(Ω_c)
else
    Ω_c = [symbols("Ω_c_$i") for i in 1:ndim]
end
Eepsym = [symbols("Eepsym_$i$j$k$l") for i in 1:ndim, j in 1:ndim, k in 1:ndim, l in 1:ndim]
Fepsym = [symbols("Fepsym_$i$j$k$l") for i in 1:ndim, j in 1:ndim, k in 1:ndim, l in 1:ndim]
Kepsym = [symbols("Kepsym_$i$j$k$l") for i in 1:ndim, j in 1:ndim, k in 1:ndim, l in 1:ndim]
Mepsym = [symbols("Mepsym_$i$j$k$l") for i in 1:ndim, j in 1:ndim, k in 1:ndim, l in 1:ndim]

# Levi-Civita symbol
function LeviCivita(i::Int, j::Int, k::Int)::Int
    if (i, j, k) == (1, 2, 3) || (i, j, k) == (2, 3, 1) || (i, j, k) == (3, 1, 2)
        return 1
    elseif (i, j, k) == (3, 2, 1) || (i, j, k) == (1, 3, 2) || (i, j, k) == (2, 1, 3)
        return -1
    else
        return 0
    end
end


# Solution rules with fake variables so we can cancel the exponentials
function u(x, t)
    u_sol = U*exp(s*t + (2*π*im/Λ)*sum(x.*n) + fake_s + fake_Λ)
    return u_sol
end


function ω_c(x, t)
    ω_c_sol = Ω_c*exp(s*t + (2*π*im/Λ)*sum(x.*n) + fake_s + fake_Λ)
    return ω_c_sol
end

#= Write some supplementary tensors to declare symbolic variables and to aid
TensorOperations not be overwhelmed by too much maths at once=#
LevCiv = [LeviCivita(i, j, k) for i in 1:ndim, j in 1:ndim, k in 1:ndim]
mombalance = [symbols("mom_$i") for i in 1:ndim]
angmombalance = [symbols("angmom_$i") for i in 1:ndim]
u_first_derivative = [symbols("u_$i$j") for i in 1:ndim, j in 1:ndim]
ω_first_derivative = [symbols("ω_$i$j") for i in 1:ndim, j in 1:ndim]
for i in 1:ndim
    for j in 1:ndim
        if j == 2
            u_first_derivative[i, j] = (1/r)*diff(u(x, t)[i], x[j])
            ω_first_derivative[i, j] = (1/r)*diff(ω_c(x, t)[i], x[j])
        else
            u_first_derivative[i, j] = diff(u(x, t)[i], x[j])
            ω_first_derivative[i, j] = diff(ω_c(x, t)[i], x[j])
        end
    end
end
u_second_derivative = [symbols("u_$i$j$k") for i in 1:ndim, j in 1:ndim, k in 1:ndim]
ω_second_derivative = [symbols("ω_$i$j$k") for i in 1:ndim, j in 1:ndim, k in 1:ndim]
for i in 1:ndim
    for j in 1:ndim
        for k in 1:ndim
            if k == 2
                u_second_derivative[i, j, k] = (1/r)*diff(u_first_derivative[i, j], x[k])
                ω_second_derivative[i, j, k] = (1/r)*diff(ω_first_derivative[i, j], x[k])
            else
                u_second_derivative[i, j, k] = diff(u_first_derivative[i, j], x[k])
                ω_second_derivative[i, j, k] = diff(ω_first_derivative[i, j], x[k])
            end
        end
    end
end
u_time_derivative = [diff(u(x, t)[i], t, t) for i in 1:ndim]
ω_time_derivative = [diff(ω_c(x, t)[i], t, t) for i in 1:ndim]
raw_ω = [ω_c(x, t)[i] for i in 1:ndim]
cylindrical_linear_momentum_balance = [symbols("clmb_$i") for i in 1:ndim]
cylindrical_angular_momentum_balance = [symbols("camb_$i") for i in 1:ndim]
u_2diff1 = u_second_derivative[:, :, 1]
u_2diff2 = u_second_derivative[:, :, 2]
u_2diff3 = u_second_derivative[:, :, 3]
ω_1diffr = ω_first_derivative[:, 1]
ω_1diffθ = ω_first_derivative[:, 2]
ω_1diffz = ω_first_derivative[:, 3]
ω_2diffr = ω_second_derivative[:, :, 1]
ω_2diffθ = ω_second_derivative[:, :, 2]
ω_2diffz = ω_second_derivative[:, :, 3]
pure_γ = [symbols("pure_γ") for k in 1:ndim, l in 1:ndim]
γ_with_r = [symbols("γ_with_r") for k in 1:ndim, l in 1:ndim]
γ_with_θ = [symbols("γ_with_θ") for k in 1:ndim, l in 1:ndim]
γ_with_z = [symbols("γ_with_z") for k in 1:ndim, l in 1:ndim]
pure_κ = [symbols("pure_κ") for k in 1:ndim, l in 1:ndim]
κ_with_r = [symbols("γ_with_r") for k in 1:ndim, l in 1:ndim]
κ_with_θ = [symbols("γ_with_θ") for k in 1:ndim, l in 1:ndim]
κ_with_z = [symbols("γ_with_z") for k in 1:ndim, l in 1:ndim]
torsional_part_r = [symbols("tpr") for k in 1:ndim, l in 1:ndim]
torsional_part_θ = [symbols("tpθ") for k in 1:ndim, l in 1:ndim]
torsional_part_z = [symbols("tpz") for k in 1:ndim, l in 1:ndim]
torsional_part = [symbols("tp") for k in 1:ndim, l in 1:ndim]
Eepsym11 = Eepsym[1, 1, :, :]
Fepsym11 = Fepsym[1, 1, :, :]
Eepsym12 = Eepsym[1, 2, :, :]
Fepsym12 = Fepsym[1, 2, :, :]
Eepsym13 = Eepsym[1, 3, :, :]
Fepsym13 = Fepsym[1, 3, :, :]
Eepsym21 = Eepsym[2, 1, :, :]
Fepsym21 = Fepsym[2, 1, :, :]
Eepsym22 = Eepsym[2, 2, :, :]
Fepsym22 = Fepsym[2, 2, :, :]
Eepsym23 = Eepsym[2, 3, :, :]
Fepsym23 = Fepsym[2, 3, :, :]
Eepsym31 = Eepsym[3, 1, :, :]
Fepsym31 = Fepsym[3, 1, :, :]
Eepsym32 = Eepsym[3, 2, :, :]
Fepsym32 = Fepsym[3, 2, :, :]
Eepsym33 = Eepsym[3, 3, :, :]
Fepsym33 = Fepsym[3, 3, :, :]
u_r_t2 = u_time_derivative[1]
u_θ_t2 = u_time_derivative[2]
u_z_t2 = u_time_derivative[3]
Kepsym11 = Kepsym[1, 1, :, :]
Mepsym11 = Mepsym[1, 1, :, :]
Kepsym12 = Kepsym[1, 2, :, :]
Mepsym12 = Mepsym[1, 2, :, :]
Kepsym13 = Kepsym[1, 3, :, :]
Mepsym13 = Mepsym[1, 3, :, :]
Kepsym21 = Kepsym[2, 1, :, :]
Mepsym21 = Mepsym[2, 1, :, :]
Kepsym22 = Kepsym[2, 2, :, :]
Mepsym22 = Mepsym[2, 2, :, :]
Kepsym23 = Kepsym[2, 3, :, :]
Mepsym23 = Mepsym[2, 3, :, :]
Kepsym31 = Kepsym[3, 1, :, :]
Mepsym31 = Mepsym[3, 1, :, :]
Kepsym32 = Kepsym[3, 2, :, :]
Mepsym32 = Mepsym[3, 2, :, :]
Kepsym33 = Kepsym[3, 3, :, :]
Mepsym33 = Mepsym[3, 3, :, :]
ω_r_t2 = ω_time_derivative[1]
ω_θ_t2 = ω_time_derivative[2]
ω_z_t2 = ω_time_derivative[3]
first = symbols("0.0")
second = symbols("0.0")
third = symbols("0.0")
fourth = symbols("0.0")
fifth = symbols("0.0")
sixth = symbols("0.0")
seventh = symbols("0.0")
eighth = symbols("0.0")
nineth = symbols("0.0")
tenth = symbols("0.0")
eleventh = symbols("0.0")
twelfth = symbols(:"0.0")
thirteenth = symbols("0.0")
fourteenth = symbols("0.0")
fifteenth = symbols("0.0")
sixteenth = symbols("0.0")
seventeenth = symbols("0.0")
eighteenth = symbols("0.0")
nineteenth = symbols("0.0")
twentieth = symbols("0.0")
twenty_first = symbols("0.0")
twenty_second = symbols("0.0")
twenty_third = symbols("0.0")
twenty_fourth = symbols("0.0")
twenty_fifth = symbols("0.0")
twenty_sixth = symbols("0.0")
twenty_seventh = symbols("0.0")
twenty_eighth = symbols("0.0")
twenty_nineth = symbols("0.0")
thirtieth = symbols("0.0")
thirty_first = symbols("0.0")
thirty_second = symbols("0.0")
thirty_third = symbols("0.0")
thirty_fourth = symbols("0.0")
thirty_fifth = symbols("0.0")
thirty_sixth = symbols("0.0")
thirty_seventh = symbols("0.0")
thirty_eighth = symbols("0.0")
thirty_nineth = symbols("0.0")
fortieth = symbols("0.0")
function cylindrical_linear(x, t)
    first = symbols("0.0")
    second = symbols("0.0")
    third = symbols("0.0")
    fourth = symbols("0.0")
    fifth = symbols("0.0")
    sixth = symbols("0.0")
    seventh = symbols("0.0")
    eighth = symbols("0.0")
    nineth = symbols("0.0")
    tenth = symbols("0.0")
    eleventh = symbols("0.0")
    twelfth = symbols(:"0.0")
    thirteenth = symbols("0.0")
    fourteenth = symbols("0.0")
    fifteenth = symbols("0.0")
    sixteenth = symbols("0.0")
    seventeenth = symbols("0.0")
    eighteenth = symbols("0.0")
    nineteenth = symbols("0.0")
    twentieth = symbols("0.0")
    twenty_first = symbols("0.0")
    twenty_second = symbols("0.0")
    twenty_third = symbols("0.0")
    twenty_fourth = symbols("0.0")
    twenty_fifth = symbols("0.0")
    twenty_sixth = symbols("0.0")
    twenty_seventh = symbols("0.0")
    twenty_eighth = symbols("0.0")

    # Re-useable components
    for k in 1:ndim
        for l in 1:ndim
            for m in 1:ndim
                # Get the Cosserat rotation components in the strain
                if m == 1
                    torsional_part_r[k, l] = LevCiv[k, l, m]*ω_1diffr[m]
                    torsional_part_θ[k, l] = LevCiv[k, l, m]*ω_1diffθ[m]
                    torsional_part_z[k, l] = LevCiv[k, l, m]*ω_1diffz[m]
                    torsional_part[k, l] = LevCiv[k, l, m]*raw_ω[m]
                end
                torsional_part_r[k, l] = torsional_part_r[k, l] + LevCiv[k, l, m]*ω_1diffr[m]
                torsional_part_θ[k, l] = torsional_part_θ[k, l] + LevCiv[k, l, m]*ω_1diffθ[m]
                torsional_part_z[k, l] = torsional_part_z[k, l] + LevCiv[k, l, m]*ω_1diffz[m]
                torsional_part[k, l] = torsional_part[k, l] + LevCiv[k, l, m]*raw_ω[m]
            end
            # Sum it up 
            pure_γ[k, l] = u_first_derivative[k, l] + torsional_part[k, l]
            γ_with_r[k, l] = u_2diff3[k, l] + torsional_part_r[k, l]
            γ_with_θ[k, l] = u_2diff2[k, l] + torsional_part_θ[k, l]
            γ_with_z[k, l] = u_2diff3[k, l] + torsional_part_z[k, l]
            pure_κ[k, l] = ω_first_derivative[k, l]
            if l == 2
                if k == 1
                    pure_γ[k, l] = pure_γ[k, l] - u(x, t)[2]/r
                    γ_with_r[k, l] = γ_with_r[k, l] - (1/r)*u_first_derivative[2, 1] + u(x, t)[2]/(r^2)
                    γ_with_θ[k, l] = γ_with_θ[k, l] - (1/r)*u_first_derivative[2, 2] # Second power of r taken care of in u_first_derivative
                    γ_with_z[k, l] = γ_with_z[k, l] - (1/r)*u_first_derivative[2, 3]
                    pure_κ[k, l] = pure_κ[k, l] - ω_c(x, t)[2]/r
                elseif k == 2
                    pure_γ[k, l] = pure_γ[k, l] + u(x, t)[1]/r
                    γ_with_r[k, l] = γ_with_r[k, l] + (1/r)*u_first_derivative[1, 1] - u(x, t)[1]/(r^2)
                    γ_with_θ[k, l] = γ_with_θ[k, l] + (1/r)*u_first_derivative[1, 2] # Second power of r taken care of in u_first_derivative
                    γ_with_z[k, l] = γ_with_z[k, l] + (1/r)*u_first_derivative[1, 3]
                    pure_κ[k, l] = pure_κ[k, l] + ω_c(x, t)[1]/r
                end
            end
        end
    end

    # Radial momentum balance
    for k in 1:ndim
        for l in 1:ndim
            if k == 1
                if l == 1
                    first = Eepsym11[k, l]*γ_with_r[k, l]
                    second = Fepsym11[k, l]*ω_2diffr[k, l]
                    third = Eepsym21[k, l]*γ_with_θ[k, l]
                    fourth = Fepsym21[k, l]*ω_2diffθ[k, l]
                    fifth = Eepsym11[k, l]*pure_γ[k, l]
                    sixth = Fepsym11[k, l]*ω_first_derivative[k, l]
                    seventh = Eepsym22[k, l]*pure_γ[k, l]
                    eighth = Fepsym22[k, l]*ω_first_derivative[k, l]
                    nineth = Eepsym31[k, l]*γ_with_z[k, l]
                    tenth = Fepsym31[k, l]*ω_2diffz[k, l]
                end
            end
            first = first + Eepsym11[k, l]*γ_with_r[k, l]
            second = second + Fepsym11[k, l]*ω_2diffr[k, l]
            third = third + Eepsym21[k, l]*γ_with_θ[k, l]
            fourth = fourth + Fepsym21[k, l]*ω_2diffθ[k, l]
            fifth = fifth + Eepsym11[k, l]*pure_γ[k, l]
            sixth = sixth + Fepsym11[k, l]*ω_first_derivative[k, l]
            seventh = seventh + Eepsym22[k, l]*pure_γ[k, l]
            eighth = eighth + Fepsym22[k, l]*ω_first_derivative[k, l]
            nineth = nineth + Eepsym31[k, l]*γ_with_z[k, l]
            tenth = tenth + Fepsym31[k, l]*ω_2diffz[k, l]
        end
    end
    radial_linear = (first + second) + (1/r)*(third + fourth) + (1/r)*((fifth + sixth) - (seventh + eighth)) + (nineth + tenth) - ρ*u_r_t2

    # Angular momentum balance
    for k in 1:ndim
        for l in 1:ndim
            if k == 1
                if l == 1
                    eleventh = Eepsym12[k, l]*γ_with_r[k, l]
                    twelfth = Fepsym12[k, l]*ω_2diffr[k, l]
                    thirteenth = Eepsym22[k, l]*γ_with_θ[k, l]
                    fourteenth = Fepsym22[k, l]*ω_2diffθ[k, l]
                    fifteenth = Eepsym12[k, l]*pure_γ[k, l]
                    sixteenth = Fepsym12[k, l]*ω_first_derivative[k, l]
                    seventeenth = Eepsym21[k, l]*pure_γ[k, l]
                    eighteenth = Fepsym21[k, l]*ω_first_derivative[k, l]
                    nineteenth = Eepsym32[k, l]*γ_with_z[k, l]
                    twentieth = Fepsym32[k, l]*ω_2diffz[k, l]
                end
            end
            eleventh = eleventh + Eepsym12[k, l]*γ_with_r[k, l]
            twelfth = twelfth + Fepsym12[k, l]*ω_2diffr[k, l]
            thirteenth = thirteenth + Eepsym22[k, l]*γ_with_θ[k, l]
            fourteenth = fourteenth + Fepsym22[k, l]*ω_2diffθ[k, l]
            fifteenth = fifteenth + Eepsym12[k, l]*pure_γ[k, l]
            sixteenth = sixteenth + Fepsym12[k, l]*ω_first_derivative[k, l]
            seventeenth = seventeenth + Eepsym21[k, l]*pure_γ[k, l]
            eighteenth = eighteenth + Fepsym21[k, l]*ω_first_derivative[k, l]
            nineteenth = nineteenth + Eepsym32[k, l]*γ_with_z[k, l]
            twentieth = twentieth + Fepsym32[k, l]*ω_2diffz[k, l]
        end
    end
    angular_linear = (eleventh + twelfth) + (1/r)*(thirteenth + fourteenth) + (1/r)*((fifteenth + sixteenth) + (seventeenth + eighteenth)) + (nineteenth + twentieth) - ρ*u_θ_t2

    # Vertical momentum balance
    for k in 1:ndim
        for l in 1:ndim
            if k == 1
                if l == 1
                    twenty_first = Eepsym13[k, l]*γ_with_r[k, l]
                    twenty_second = Fepsym13[k, l]*ω_2diffr[k, l]
                    twenty_third = Eepsym23[k, l]*γ_with_θ[k, l]
                    twenty_fourth = Fepsym23[k, l]*ω_2diffθ[k, l]
                    twenty_fifth = Eepsym13[k, l]*pure_γ[k, l]
                    twenty_sixth = Fepsym13[k, l]*ω_first_derivative[k, l]
                    twenty_seventh = Eepsym33[k, l]*γ_with_z[k, l]
                    twenty_eighth = Fepsym33[k, l]*ω_2diffz[k, l]
                end
            end
            twenty_first = twenty_first + Eepsym13[k, l]*γ_with_r[k, l]
            twenty_second = twenty_second + Fepsym13[k, l]*ω_2diffr[k, l]
            twenty_third = twenty_third + Eepsym23[k, l]*γ_with_θ[k, l]
            twenty_fourth = twenty_fourth + Fepsym23[k, l]*ω_2diffθ[k, l]
            twenty_fifth = twenty_fifth + Eepsym13[k, l]*pure_γ[k, l]
            twenty_sixth = twenty_sixth + Fepsym13[k, l]*ω_first_derivative[k, l]
            twenty_seventh = twenty_seventh + Eepsym33[k, l]*γ_with_z[k, l]
            twenty_eighth = twenty_eighth + Fepsym33[k, l]*ω_2diffz[k, l]
        end
    end
    vertical_linear = (twenty_first + twenty_second) + (1/r)*(twenty_third + twenty_fourth) + (1/r)*(twenty_fifth + twenty_sixth) + (twenty_seventh + twenty_eighth) - ρ*u_z_t2

    # Put them together and return
    cylindrical_linear_momentum_balance = [radial_linear; angular_linear; vertical_linear]
    return cylindrical_linear_momentum_balance
end


function cylindrical_angular(x, t)
    first = symbols("0.0")
    second = symbols("0.0")
    third = symbols("0.0")
    fourth = symbols("0.0")
    fifth = symbols("0.0")
    sixth = symbols("0.0")
    seventh = symbols("0.0")
    eighth = symbols("0.0")
    nineth = symbols("0.0")
    tenth = symbols("0.0")
    eleventh = symbols("0.0")
    twelfth = symbols(:"0.0")
    thirteenth = symbols("0.0")
    fourteenth = symbols("0.0")
    fifteenth = symbols("0.0")
    sixteenth = symbols("0.0")
    seventeenth = symbols("0.0")
    eighteenth = symbols("0.0")
    nineteenth = symbols("0.0")
    twentieth = symbols("0.0")
    twenty_first = symbols("0.0")
    twenty_second = symbols("0.0")
    twenty_third = symbols("0.0")
    twenty_fourth = symbols("0.0")
    twenty_fifth = symbols("0.0")
    twenty_sixth = symbols("0.0")
    twenty_seventh = symbols("0.0")
    twenty_eighth = symbols("0.0")
    twenty_nineth = symbols("0.0")
    thirtieth = symbols("0.0")
    thirty_first = symbols("0.0")
    thirty_second = symbols("0.0")
    thirty_third = symbols("0.0")
    thirty_fourth = symbols("0.0")
    thirty_fifth = symbols("0.0")
    thirty_sixth = symbols("0.0")
    thirty_seventh = symbols("0.0")
    thirty_eighth = symbols("0.0")
    thirty_nineth = symbols("0.0")
    fortieth = symbols("0.0")

    # Re-useable components
    for k in 1:ndim
        for l in 1:ndim
            for m in 1:ndim
                if m == 1
                    torsional_part_r[k, l] = LevCiv[k, l, m]*ω_1diffr[m]
                    torsional_part_θ[k, l] = LevCiv[k, l, m]*ω_1diffθ[m]
                    torsional_part_z[k, l] = LevCiv[k, l, m]*ω_1diffz[m]
                    torsional_part[k, l] = LevCiv[k, l, m]*raw_ω[m]
                end
                torsional_part_r[k, l] = torsional_part_r[k, l] + LevCiv[k, l, m]*ω_1diffr[m]
                torsional_part_θ[k, l] = torsional_part_θ[k, l] + LevCiv[k, l, m]*ω_1diffθ[m]
                torsional_part_z[k, l] = torsional_part_z[k, l] + LevCiv[k, l, m]*ω_1diffz[m]
                torsional_part[k, l] = torsional_part[k, l] + LevCiv[k, l, m]*raw_ω[m]
            end
            γ_with_r[k, l] = u_2diff3[k, l] + torsional_part_r[k, l]
            γ_with_θ[k, l] = u_2diff2[k, l] + torsional_part_θ[k, l]
            γ_with_z[k, l] = u_2diff3[k, l] + torsional_part_z[k, l]
            pure_γ[k, l] = u_first_derivative[k, l] + torsional_part[k, l]
        end
    end

    # Radial angular momentum balance
    for k in 1:ndim
        for l in 1:ndim
            if k == 1
                if l == 1
                    first = Kepsym11[k, l]*γ_with_r[k, l]
                    second = Mepsym11[k, l]*ω_2diffr[k, l]
                    third = Kepsym21[k, l]*γ_with_θ[k, l]
                    fourth = Mepsym21[k, l]*ω_2diffθ[k, l]
                    fifth = Kepsym31[k, l]*γ_with_z[k, l]
                    sixth = Mepsym31[k, l]*ω_2diffz[k, l]
                    seventh = Kepsym11[k, l]*pure_γ[k, l]
                    eighth = Mepsym11[k, l]*ω_first_derivative[k, l]
                    nineth = Kepsym22[k, l]*pure_γ[k, l]
                    tenth = Mepsym22[k, l]*ω_first_derivative[k, l]
                    eleventh = Eepsym23[k, l]*pure_γ[k, l]
                    twelfth = Fepsym23[k, l]*ω_first_derivative[k, l]
                    thirteenth = Eepsym32[k, l]*pure_γ[k, l]
                    fourteenth = Fepsym32[k, l]*ω_first_derivative[k, l]
                end
            end
            first = first + Kepsym11[k, l]*γ_with_r[k, l]
            second = second + Mepsym11[k, l]*ω_2diffr[k, l]
            third = third + Kepsym21[k, l]*γ_with_θ[k, l]
            fourth = fourth + Mepsym21[k, l]*ω_2diffθ[k, l]
            fifth = fifth + Kepsym31[k, l]*γ_with_z[k, l]
            sixth = sixth + Mepsym31[k, l]*ω_2diffz[k, l]
            seventh = seventh + Kepsym11[k, l]*pure_γ[k, l]
            eighth = eighth + Mepsym11[k, l]*ω_first_derivative[k, l]
            nineth = nineth + Kepsym22[k, l]*pure_γ[k, l]
            tenth = tenth + Mepsym22[k, l]*ω_first_derivative[k, l]
            eleventh = eleventh + Eepsym23[k, l]*pure_γ[k, l]
            twelfth = twelfth + Fepsym23[k, l]*ω_first_derivative[k, l]
            thirteenth = thirteenth + Eepsym32[k, l]*pure_γ[k, l]
            fourteenth = fourteenth + Fepsym32[k, l]*ω_first_derivative[k, l]
        end
    end
    radial_angular = (first + second) + (1/r)*(third + fourth) + (fifth + sixth) + (1/r)*((seventh + eighth) - (nineth + tenth)) + (eleventh + twelfth) - (thirteenth + fourteenth) - Irot*ω_r_t2

    # Angular angular momentum balance
    for k in 1:ndim
        for l in 1:ndim
            if k == 1
                if l == 1
                    fifteenth = Kepsym12[k, l]*γ_with_r[k, l]
                    sixteenth = Mepsym12[k, l]*ω_2diffr[k, l]
                    seventeenth = Kepsym22[k, l]*γ_with_θ[k, l]
                    eighteenth = Mepsym22[k, l]*ω_2diffθ[k, l]
                    nineteenth = Kepsym32[k, l]*γ_with_z[k, l]
                    twentieth = Mepsym32[k, l]*ω_2diffz[k, l]
                    twenty_first = Kepsym12[k, l]*pure_γ[k, l]
                    twenty_second = Mepsym12[k, l]*ω_first_derivative[k, l]
                    twenty_third = Kepsym21[k, l]*pure_γ[k, l]
                    twenty_fourth = Mepsym21[k, l]*ω_first_derivative[k, l]
                    twenty_fifth = Eepsym31[k, l]*pure_γ[k, l]
                    twenty_sixth = Fepsym31[k, l]*ω_first_derivative[k, l]
                    twenty_seventh = Eepsym13[k, l]*pure_γ[k, l]
                    twenty_eighth = Fepsym13[k, l]*ω_first_derivative[k, l]
                end
            end
            fifteenth = fifteenth + Kepsym12[k, l]*γ_with_r[k, l]
            sixteenth = sixteenth + Mepsym12[k, l]*ω_2diffr[k, l]
            seventeenth = seventeenth + Kepsym22[k, l]*γ_with_θ[k, l]
            eighteenth = eighteenth + Mepsym22[k, l]*ω_2diffθ[k, l]
            nineteenth = nineteenth + Kepsym32[k, l]*γ_with_z[k, l]
            twentieth = twentieth + Mepsym32[k, l]*ω_2diffz[k, l]
            twenty_first = twenty_first + Kepsym12[k, l]*pure_γ[k, l]
            twenty_second = twenty_second + Mepsym12[k, l]*ω_first_derivative[k, l]
            twenty_third = twenty_third + Kepsym21[k, l]*pure_γ[k, l]
            twenty_fourth = twenty_fourth + Mepsym21[k, l]*ω_first_derivative[k, l]
            twenty_fifth = twenty_fifth + Eepsym31[k, l]*pure_γ[k, l]
            twenty_sixth = twenty_sixth + Fepsym31[k, l]*ω_first_derivative[k, l]
            twenty_seventh = twenty_seventh + Eepsym13[k, l]*pure_γ[k, l]
            twenty_eighth = twenty_eighth + Fepsym13[k, l]*ω_first_derivative[k, l]
        end
    end
    angular_angular = (fifteenth + sixteenth) + (1/r)*(seventeenth + eighteenth) + (nineteenth + twentieth) + (1/r)*((twenty_first + twenty_second) + (twenty_third + twenty_fourth)) + (twenty_fifth + twenty_sixth) - (twenty_seventh + twenty_eighth) - Irot*ω_θ_t2

    # Vertical angular momentum balance
    for k in 1:ndim
        for l in 1:ndim
            if k == 1
                if l == 1
                    twenty_nineth = Kepsym13[k, l]*γ_with_r[k, l]
                    thirtieth = Mepsym13[k, l]*ω_2diffr[k, l]
                    thirty_first = Kepsym23[k, l]*γ_with_θ[k, l]
                    thirty_second = Mepsym23[k, l]*ω_2diffθ[k, l]
                    thirty_third = Kepsym33[k, l]*γ_with_z[k, l]
                    thirty_fourth = Mepsym33[k, l]*ω_2diffz[k, l]
                    thirty_fifth = Kepsym13[k, l]*pure_γ[k, l]
                    thirty_sixth = Mepsym13[k, l]*ω_first_derivative[k, l]
                    thirty_seventh = Eepsym12[k, l]*pure_γ[k, l]
                    thirty_eighth = Fepsym12[k, l]*ω_first_derivative[k, l]
                    thirty_nineth = Eepsym21[k, l]*pure_γ[k, l]
                    fortieth = Fepsym21[k, l]*ω_first_derivative[k, l]
                end
            end
            twenty_nineth = twenty_nineth + Kepsym13[k, l]*γ_with_r[k, l]
            thirtieth = thirtieth + Mepsym13[k, l]*ω_2diffr[k, l]
            thirty_first = thirty_first + Kepsym23[k, l]*γ_with_θ[k, l]
            thirty_second = thirty_second + Mepsym23[k, l]*ω_2diffθ[k, l]
            thirty_third = thirty_third + Kepsym33[k, l]*γ_with_z[k, l]
            thirty_fourth = thirty_fourth + Mepsym33[k, l]*ω_2diffz[k, l]
            thirty_fifth = thirty_fifth + Kepsym13[k, l]*pure_γ[k, l]
            thirty_sixth = thirty_sixth + Mepsym13[k, l]*ω_first_derivative[k, l]
            thirty_seventh = thirty_seventh + Eepsym12[k, l]*pure_γ[k, l]
            thirty_eighth = thirty_eighth + Fepsym12[k, l]*ω_first_derivative[k, l]
            thirty_nineth = thirty_nineth + Eepsym21[k, l]*pure_γ[k, l]
            fortieth = fortieth + Fepsym21[k, l]*ω_first_derivative[k, l]
        end
    end
    vertical_angular = (twenty_nineth + thirtieth) + (1/r)*(thirty_first + thirty_second) + (thirty_third + thirty_fourth) + (1/r)*(thirty_fifth + thirty_sixth) + (thirty_seventh + thirty_eighth) - (thirty_nineth + fortieth) - Irot*ω_z_t2

    # Put them together and return
    cylindrical_angular_momentum_balance = [radial_angular; angular_angular; vertical_angular]
    return cylindrical_angular_momentum_balance
end


# Get rid of the exponentials
solved_sans_exps = [symbols("sse_$i") for i in 1:2*ndim]
function balance_equations(x, t)
    balanced = vcat(cylindrical_linear(x, t), cylindrical_angular(x, t))
    return balanced
end
for i in 1:2*ndim
    solved_sans_exps[i] = subs(balance_equations(x, t)[i], fake_s=>-1*s*t, fake_Λ=>(-2*π*im/Λ)*sum(x.*n))
end


# Get the coefficient matrix
coefficient_matrix = [symbols("res$i$j") for i in 1:2*ndim, j in 1:2*ndim]
sq = symbols(:sq)
in_terms_of = vcat(U, Ω_c)
for i in 1:2*ndim
    for j in 1:2*ndim
        #= Get the terms that give the U_jth item in the ith momentum equation
        and reduce the power of s=#
        coefficient_matrix[i, j] = subs(solved_sans_exps[i], in_terms_of[j]=>1, s^2=>sq)
        for k in 1:2*ndim
            if j != k
                # Set to zero all the other ones
                coefficient_matrix[i, j] = subs(coefficient_matrix[i, j], in_terms_of[k]=>0)
            end
        end
    end
end
