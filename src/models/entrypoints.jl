"""entrypoints.jl

Models 统一流程入口：
- 扫描：run_tmu_scan / run_trho_scan / run_magnetic_scan
- 工作流：solve_gap_and_transport / solve_gap_and_meson_point

当前采用统一入口策略：
- 业务流程模块统一位于 `src/models/*` 域并由 `Models` 暴露入口；
- 调用方应通过 `Models` 模块显式访问工作流能力。
"""


const _charged_gbu_load_lock = ReentrantLock()
"""Default smoke-production infinite-thermal charged GBU freezeout scan.

The generic legacy MesonDensity compatibility APIs remain explicit and are not
silently rewritten by this entrypoint.
"""
function run_charged_gbu_freezeout_scan(;kwargs...)
    lock(_charged_gbu_load_lock) do
        isdefined(Main,:ChargedGBUResearchWorkflow) || Base.include(Main,
            joinpath(@__DIR__,"workflow_apps","ChargedGBUResearchWorkflow.jl"))
    end
    return Base.invokelatest(() -> Main.ChargedGBUResearchWorkflow.run_scan(;kwargs...))
end

using .TmuScan: run_tmu_scan
using .TrhoScan: run_trho_scan, build_default_rho_grid
using .MagneticScan: run_magnetic_scan
using .FreezeoutPathScan: run_freezeout_fixedmu_scan
using .MesonMassPathScan: run_meson_mass_path_scan, run_freezeout_meson_mass_scan, run_isentropic_meson_mass_scan
using .FreezeoutMesonDensityScan: run_freezeout_meson_density_scan
using .CrossoverMesonDensityScan: run_crossover_meson_density_scan
using .ExternalPathMesonDensityScan: run_external_path_meson_density_scan
using .TransportWorkflow: solve_gap_and_transport, solve_transport_from_equilibrium
using .MesonMassWorkflow: solve_gap_and_meson_point, solve_meson_point_from_equilibrium
using .MesonDensityWorkflow: solve_meson_density_from_meson_point, solve_gap_and_meson_density_point,
    solve_phase_shift_point_diagnostic_from_meson_point, solve_phase_shift_derivative_reference_from_meson_point
using .MesonThermoWorkflow: solve_meson_thermo_from_meson_point, solve_gap_and_meson_thermo_point,
    build_meson_thermo_contract_row
using .GasLiquidWorkflow: solve_gas_liquid_point, solve_gas_liquid_rmf_point,
    run_gas_liquid_tmu_scan, run_gas_liquid_trho_scan, build_gas_liquid_result_row, build_gas_liquid_manifest
using .RotationWorkflow: solve_rotation_point
@inline function default_scan_numeric_options()
    return (p_num=24, t_num=8)
end

@inline function _resolve_numeric_option(value, fallback::Int, name::Symbol)
    value === nothing && return fallback
    value isa Real && !(value isa Bool) && isfinite(value) && isinteger(value) ||
        throw(ArgumentError("$(name) must be a positive integer"))
    resolved = try
        Int(value)
    catch err
        err isa InexactError || rethrow()
        throw(ArgumentError("$(name) is outside the supported integer range"))
    end
    resolved > 0 || throw(ArgumentError("$(name) must be positive, got $(resolved)"))
    return resolved
end

@inline function _resolve_real_option(value, name::Symbol)
    value isa Real && !(value isa Bool) || throw(ArgumentError("$(name) must be a real number"))
    val = Float64(value)
    isfinite(val) || throw(ArgumentError("$(name) must be finite, got $(value)"))
    return val
end

@inline function _resolve_temperature_mev(T_mev, t_mev)
    chosen = T_mev === nothing ? t_mev : T_mev
    chosen === nothing && throw(ArgumentError("Missing required parameter: T_mev"))
    return _resolve_real_option(chosen, :T_mev)
end

@inline function _resolve_mu_mev(mu_mev, mu, rho_target)
    chosen = mu_mev === nothing ? mu : mu_mev
    if rho_target === nothing
        chosen === nothing && throw(ArgumentError("Missing required parameter: mu_mev (for FixedMu mode)"))
    elseif chosen === nothing
        return 0.0
    end
    return _resolve_real_option(chosen, :mu_mev)
end

function solve_pnjl_point(;
    T_mev=nothing,
    t_mev=nothing,
    mu_mev=nothing,
    mu=nothing,
    rho_target=nothing,
    xi=0.0,
    p_num=nothing,
    t_num=nothing,
    allow_seed_fallback=true,
)
    numeric = default_scan_numeric_options()
    resolved_p_num = _resolve_numeric_option(p_num, numeric.p_num, :p_num)
    resolved_t_num = _resolve_numeric_option(t_num, numeric.t_num, :t_num)
    resolved_xi = _resolve_real_option(xi, :xi)
    resolved_T_mev = _resolve_temperature_mev(T_mev, t_mev)
    resolved_mu_mev = _resolve_mu_mev(mu_mev, mu, rho_target)
    T_fm = resolved_T_mev / Main.Constants_PNJL.ħc_MeV_fm

    model = create_model(:PNJL)

    if rho_target !== nothing
        resolved_rho_target = _resolve_real_option(rho_target, :rho_target)
        mu_seed_fm = resolved_mu_mev / Main.Constants_PNJL.ħc_MeV_fm
        seed_fallback_used = false
        seed_state = try
            st_seed = solve_gap(model, T_fm, mu_seed_fm; xi=resolved_xi, p_num=resolved_p_num, t_num=resolved_t_num)
            state_vector(st_seed)
        catch err
            if !Bool(allow_seed_fallback)
                rethrow(err)
            end
            seed_fallback_used = true
            @warn "PNJL fixed-rho seed solve failed; falling back to default seed" T_mev=resolved_T_mev mu_seed_mev=resolved_mu_mev rho_target=resolved_rho_target xi=resolved_xi exception=(err, catch_backtrace())
            [0.02, 0.02, 0.03, 0.5, 0.5]
        end

        r = solve_constraint(
            model,
            FixedRho(resolved_rho_target),
            T_fm;
            seed_guess=seed_state,
            mu0=mu_seed_fm,
            xi=resolved_xi,
            p_num=resolved_p_num,
            t_num=resolved_t_num,
            residual_norm_max=1e-6,
        )
        return (
            converged=r.converged,
            omega=r.omega,
            pressure=r.pressure,
            rho_norm=r.rho_norm,
            entropy=r.entropy,
            energy=r.energy,
            iterations=r.iterations,
            residual_norm=r.residual_norm,
            convergence=solver_convergence_view(r),
            xi=resolved_xi,
            seed_fallback_used=seed_fallback_used,
            x_state=collect(r.x_state),
            mu_vec=collect(r.mu_vec),
            masses=collect(r.masses),
        )
    end

    mu_fm = resolved_mu_mev / Main.Constants_PNJL.ħc_MeV_fm
    st = solve_gap(model, T_fm, mu_fm; xi=resolved_xi, p_num=resolved_p_num, t_num=resolved_t_num)
    x_state = state_vector(st)
    mu_vec = normalize_mu_vec(mu_fm)
    omega_val = omega(model, x_state, T_fm, mu_vec; p_num=resolved_p_num, t_num=resolved_t_num, xi=resolved_xi)
    pressure = -omega_val
    rho = number_densities(model, x_state, T_fm, mu_vec; p_num=resolved_p_num, t_num=resolved_t_num, xi=resolved_xi)
    rho_norm = sum(rho.quark - rho.antiquark) / (3.0 * Main.Constants_PNJL.ρ0_inv_fm3)
    masses = calculate_mass_vec(model, meanfield_state(x_state).phi)
    return (
        converged=true,
        omega=omega_val,
        pressure=pressure,
        rho_norm=rho_norm,
        entropy=NaN,
        energy=NaN,
        iterations=0,
        residual_norm=NaN,
        convergence=solver_convergence_view(nothing),
        xi=resolved_xi,
        seed_fallback_used=false,
        x_state=collect(x_state),
        mu_vec=collect(mu_vec),
        masses=collect(masses),
    )
end

# Compatibility aliases for formulation-specific workflow calls.
solve_strict_bw_meson_density_from_meson_point(point; kwargs...) =
    solve_meson_density_from_meson_point(point; formulation=:strict_bw, kwargs...)
solve_gap_and_strict_bw_meson_density_point(T, mu; kwargs...) =
    solve_gap_and_meson_density_point(T, mu; formulation=:strict_bw, kwargs...)
solve_phase_shift_meson_density_from_meson_point(point; kwargs...) =
    solve_meson_density_from_meson_point(point; formulation=:phase_shift, kwargs...)
solve_gap_and_phase_shift_meson_density_point(T, mu; kwargs...) =
    solve_gap_and_meson_density_point(T, mu; formulation=:phase_shift, kwargs...)
solve_strict_bw_meson_thermo_from_meson_point(point; kwargs...) =
    solve_meson_thermo_from_meson_point(point; formulation=:strict_bw, kwargs...)
solve_gap_and_strict_bw_meson_thermo_point(T, mu; kwargs...) =
    solve_gap_and_meson_thermo_point(T, mu; formulation=:strict_bw, kwargs...)
solve_phase_shift_meson_thermo_from_meson_point(point; kwargs...) =
    solve_meson_thermo_from_meson_point(point; formulation=:phase_shift, kwargs...)
solve_gap_and_phase_shift_meson_thermo_point(T, mu; kwargs...) =
    solve_gap_and_meson_thermo_point(T, mu; formulation=:phase_shift, kwargs...)

transport_workflow_module() = TransportWorkflow
meson_workflow_module() = MesonMassWorkflow
meson_density_workflow_module() = MesonDensityWorkflow
meson_thermo_workflow_module() = MesonThermoWorkflow
gas_liquid_workflow_module() = GasLiquidWorkflow
rotation_workflow_module() = RotationWorkflow
magnetic_thermodynamics_module() = MagneticThermodynamics
workflow_param_adapters_module() = Main.ParameterAdapters

"""Return the workflow module for a built-in model kind."""
function workflow_module_for(model_kind::Symbol)
    model_kind === :Rotation && return RotationWorkflow
    model_kind === :GasLiquid && return GasLiquidWorkflow
    model_kind in (:NJL, :NJL2, :PNJL, :PNJLMagnetic, :RPNJL) && return TransportWorkflow
    throw(ArgumentError("unsupported model kind for workflow module resolution: $(model_kind)"))
end
