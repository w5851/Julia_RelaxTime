"""
# Polarization.jl
极化函数的计算，适用于PNJL模型中的赝标量和标量介子。

需要的函数包括B0和A函数的计算,它们的实现见 `OneLoopIntegrals.jl` 文件。
其中A函数的值A_value可以作为输入直接传入以提高效率,这是因为A函数只依赖于质量、化学势、温度和Polyakov环,与动量无关,在多次调用极化函数时可以复用。
"""
module PolarizationAniso

using Main.Constants_PNJL: N_color
using ..OneLoopIntegrals: B0, EPS_SEGMENT, EPS_K, tilde_B0_k_positive
using ..OneLoopIntegralsCorrection: B0_correction, normalize_b0_direction, tilde_B0_correction_k_positive

# In the energy-symmetrized strange-light loop at equal chemical potentials,
# both signs sample exactly the same ordered lines. Combine the occupations
# before quadrature. Keep the original energy asymmetry for unequal μ.
function moving_strange_loop(w,k,m,mp,μ,T,φ,bar,ξ,direction)
    re=im=0.0
    for (a,b) in ((m,mp),(mp,m)), λ in (-w,w)
        r,i=tilde_B0_k_positive(:combined,λ,k,a,b,μ,T,φ,bar)
        re+=r; im+=i
        if abs(ξ)>EPS_SEGMENT
            r,i=tilde_B0_correction_k_positive(:combined,λ,k,a,b,μ,T,φ,bar,ξ;b0_direction=direction)
            re+=r; im+=i
        end
    end
    return re/2,im/2
end

"""
    polarization_aniso(channel, k0, k_norm, m1, m2, μ1, μ2, T, Φ, Φbar, ξ, A1_value, A2_value, num_s_quark)
计算PNJL模型中两粒子碰撞下的赝标量(P)或标量(S)介子(通过channel标记区分)的极化函数(动量各向异性下)
返回 polarization_real, polarization_imag
"""
function polarization_aniso(channel::Symbol, k0::Real, k_norm::Real, m1::Real, m2::Real,
                                  μ1::Real, μ2::Real, T::Real, Φ::Real, Φbar::Real,
                                  ξ::Real, A1_value::Real, A2_value::Real, num_s_quark::Int;
                                  b0_direction::Symbol=:aligned)
    normalize_b0_direction(b0_direction)
    λ = k0 + μ1 - μ2
    b = polarization_loop(k0,k_norm,m1,m2,μ1,μ2,T,Φ,Φbar,ξ,num_s_quark,b0_direction)
    return polarization_from_loop(channel,λ,k_norm,m1,m2,A1_value,A2_value,b)
end

# The two spin channels differ only in their mass prefactor. Keep the
# strange-light energy symmetrization inside the shared loop.
function polarization_loop(k0,k_norm,m1,m2,μ1,μ2,T,Φ,Φbar,ξ,num_s_quark,b0_direction)
    λ = k0 + μ1 - μ2
    λ_extra = -k0 + μ1 - μ2
    B0_real, B0_imag = B0(λ, k_norm, m1, μ1, m2, μ2, T; Φ=Φ, Φbar=Φbar)
    # 当num_s_quark为1时,要恢复B0对k0的对称性
    if num_s_quark == 1 && !isequal(λ, λ_extra)
        B0_real_extra, B0_imag_extra = B0(λ_extra, k_norm, m1, μ1, m2, μ2, T; Φ=Φ, Φbar=Φbar)
        B0_real = 0.5 * (B0_real + B0_real_extra)
        B0_imag = 0.5 * (B0_imag + B0_imag_extra) 
    end

    # 计算B0函数项的修正
    if abs(ξ) > EPS_SEGMENT
        B0_corr_real, B0_corr_imag = B0_correction(λ, k_norm, m1, m2, μ1, μ2, T, Φ, Φbar, ξ; b0_direction)
        # 当num_s_quark为1时,要恢复B0对k0的对称性
        if num_s_quark == 1 && !isequal(λ, λ_extra)
            B0_corr_real_extra, B0_corr_imag_extra = B0_correction(λ_extra, k_norm, m1, m2, μ1, μ2, T, Φ, Φbar, ξ; b0_direction)
            B0_corr_real = 0.5 * (B0_corr_real + B0_corr_real_extra)
            B0_corr_imag = 0.5 * (B0_corr_imag + B0_corr_imag_extra)
        end
        B0_real += B0_corr_real
        B0_imag += B0_corr_imag
    end

    return B0_real, B0_imag
end

@inline function polarization_from_loop(channel,λ,k_norm,m1,m2,A1_value,A2_value,b)
    factor = -N_color / (8π^2)
    B0_real, B0_imag = b
    real_part = A1_value + A2_value
    imag_part = 0.0
    prefactor = k_norm^2 - λ^2
    # 根据通道选择极化函数的计算公式
    if channel == :P # 赝标量通道
        prefactor += (m1 - m2)^2
    elseif channel == :S # 标量通道
        prefactor += (m1 + m2)^2
    else
        throw(ArgumentError("Unsupported channel: $channel. Use :P or :S."))
    end
    real_part += prefactor * B0_real
    imag_part += prefactor * B0_imag
    return factor * real_part, factor * imag_part
end

"""
    polarization_with_width(channel, k0, gamma, k_norm, m1, m2, μ1, μ2, T, Φ, Φbar, ξ, A1_value, A2_value, num_s_quark)
在保持实数B0积分路径的前提下，引入复数能量 p0 = k0 + i*gamma/2 的宽度效应。
返回 polarization_real, polarization_imag
"""
function polarization_with_width(channel::Symbol, k0::T, gamma::Real, k_norm::Real,
                                 m1::Real, m2::Real, μ1::Real, μ2::Real,
                                 T0::Real, Φ::Real, Φbar::Real,
                                 ξ::Real, A1_value::Real, A2_value::Real, num_s_quark::Int;
                                 b0_direction::Symbol=:aligned) where {T<:Real}
    normalize_b0_direction(b0_direction)
    Tout = promote_type(T, typeof(gamma), typeof(k_norm), typeof(m1), typeof(m2), typeof(μ1), typeof(μ2), typeof(T0), typeof(Φ), typeof(Φbar), typeof(ξ), typeof(A1_value), typeof(A2_value))
    factor = Tout(-N_color / (8π^2))
    λ = k0 + μ1 - μ2

    # 计算B0函数项（仍走实数路径）
    B0_real, B0_imag = B0(λ, k_norm, m1, μ1, m2, μ2, T0; Φ=Φ, Φbar=Φbar)
    if num_s_quark == 1
        λ_extra = -k0 + μ1 - μ2
        B0_real_extra, B0_imag_extra = B0(λ_extra, k_norm, m1, μ1, m2, μ2, T0; Φ=Φ, Φbar=Φbar)
        B0_real = Tout(0.5) * (B0_real + B0_real_extra)
        B0_imag = Tout(0.5) * (B0_imag + B0_imag_extra)
    end

    # 计算B0函数项的修正
    if abs(ξ) > EPS_SEGMENT
        B0_corr_real, B0_corr_imag = B0_correction(λ, k_norm, m1, m2, μ1, μ2, T0, Φ, Φbar, ξ; b0_direction)
        if num_s_quark == 1
            B0_corr_real_extra, B0_corr_imag_extra = B0_correction(λ_extra, k_norm, m1, m2, μ1, μ2, T0, Φ, Φbar, ξ; b0_direction)
            B0_corr_real = Tout(0.5) * (B0_corr_real + B0_corr_real_extra)
            B0_corr_imag = Tout(0.5) * (B0_corr_imag + B0_corr_imag_extra)
        end
        B0_real += Tout(B0_corr_real)
        B0_imag += Tout(B0_corr_imag)
    end

    # 组合极化函数实部/虚部（宽度通过组合项进入）
    real_part = Tout(A1_value + A2_value)
    imag_part = zero(Tout)
    prefactor = k_norm^2 - λ^2
    if channel == :P
        prefactor += (m1 - m2)^2
    elseif channel == :S
        prefactor += (m1 + m2)^2
    else
        throw(ArgumentError("Unsupported channel: $channel. Use :P or :S."))
    end

    prefactor += Tout((gamma^2) / 4.0)
    real_part += prefactor * B0_real - gamma * λ * B0_imag
    imag_part += prefactor * B0_imag + gamma * λ * B0_real

    return factor * real_part, factor * imag_part
end

"""
    polarization_complex(channel, p0, k_norm, m1, m2, μ1, μ2, T, Φ, Φbar, ξ, A1_value, A2_value, num_s_quark)
复数能量包装接口：p0 = k0 + i*gamma/2
"""
function polarization_complex(channel::Symbol, p0::Complex{<:Real}, k_norm::Real,
                              m1::Real, m2::Real, μ1::Real, μ2::Real,
                              T::Real, Φ::Real, Φbar::Real,
                              ξ::Real, A1_value::Real, A2_value::Real, num_s_quark::Int;
                              b0_direction::Symbol=:aligned)
    k0 = real(p0)
    gamma = 2.0 * imag(p0)
    return polarization_with_width(channel, k0, gamma, k_norm,
                                   m1, m2, μ1, μ2, T, Φ, Φbar, ξ,
                                   A1_value, A2_value, num_s_quark; b0_direction)
end

end # module Polarization
