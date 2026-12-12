# Independent dense-grid pressure Hessian, with local root polishing on each branch.
using JSON3, LinearAlgebra, ForwardDiff, StaticArrays
include(joinpath(@__DIR__, "../../src/models/Models.jl"))
BLAS.set_num_threads(1)
const h = Main.Constants_PNJL.ħc_MeV_fm
const rho0 = Main.Constants_PNJL.ρ0_inv_fm3
const model = Models.create_model(:PNJL)
function pressure(m,y,xi)
    -Models.omega(m,y[1:5],y[9],y[6:8];xi,p_num=160,t_num=48)
end
mass(m,y) = Models.calculate_mass_vec(m,SVector{3}(y[1:3]))
function conditions(mode,y,g)
    n = sum(g[6:8])/3
    tail = if mode isa Models.FixedAsymmetricRho
        [n/rho0-mode.rho_target, g[6]/g[7]-mode.ud_ratio_target, g[8]-mode.s_target]
    elseif mode isa Models.FixedMuBConservedCharges
        [y[6]+2y[7]-mode.muB_fm, (g[6]-n-mode.charge_to_baryon_ratio*n)/rho0,
            (-g[8]-mode.strangeness_density_target)/rho0]
    else
        t = mode isa Models.FixedRho ? n/rho0-mode.rho_target :
            mode isa Models.FixedEntropy ? g[9]-mode.s_target : g[9]/n-mode.sigma_target
        [y[6]-y[7], y[7]-y[8], t]
    end
    return vcat(g[1:5],tail)
end
function polish(m,mode,y,xi)
    P(z) = pressure(m,z,xi)
    z = copy(y)
    for step in 1:5
        g = ForwardDiff.gradient(P,z)
        H = ForwardDiff.hessian(P,z)
        if mode isa Models.FixedMu
            r = g[1:5]
            J = H[1:5,1:5]
        else
            r = conditions(mode,z,g)
            J = ForwardDiff.jacobian(x -> conditions(mode,x,g+H*(x-z)),z)[:,1:8]
        end
        maximum(abs,r) < 5e-13 && return (;z,g,H,P=P(z),residual=maximum(abs,r))
        z[1:length(r)] -= J \ r
    end
    error("independent polish failed")
end
function bulk_check(m,r,T,mu,xi,d)
    A = d.H[1:5,1:5]
    B = hcat(d.H[1:5,9],sum(d.H[1:5,6:8];dims=2))
    dz = -(A \ B)
    tangents = vcat(dz, [0. 1.;0. 1.;0. 1.;1. 0.])
    ds = tangents' * d.H * tangents
    dm = ForwardDiff.jacobian(z->mass(m,z),d.z)*tangents
    vn = (d.g[9]*ds[2,2]-sum(d.g[6:8])*ds[1,2])/(T*det(ds))
    auto = Models.bulk_viscosity_coefficients(T,mu;xi,model=m,p_num=96,t_num=24,
        base_state=r.x_state,base_mu_vec=r.mu_vec,base_masses=r.masses)
    return (;dT=err(auto.dM_dT,dm[:,1]),dmu=err(auto.dM_dμB,dm[:,2]/3),vn=err(auto.v_n_sq,vn))
end
err(x,y) = maximum(abs.(x.-y)./max.(abs.(y),1e-12))
err(x::Real,y::Real) = abs(x-y)/max(abs(y),1e-12)
function check(m,mode,T,mu,xi;seed=nothing)
    kw = (;xi,p_num=96,t_num=24,residual_norm_max=1e-10,iterations=300)
    r = if mode isa Models.FixedMu
        # Resolve the individual branch before applying the 1e-10 acceptance
        # bound. The default NLsolve ftol=1e-9 can stop both versions too soon.
        solver = Models.NLsolveGapSolver(;xtol=1e-12,ftol=1e-12)
        opts = isnothing(seed) ? (;) : (;seed_guess=seed,seed_candidates=[seed],solver)
        Models.solve(m,mode,T,mu;kw...,opts...)
    else
        Models.solve(m,mode,T;kw...)
    end
    r.converged || error("failed solve")
    y = Float64[r.x_state...;r.mu_vec...;T]
    d = polish(m,mode,y,xi)
    energy = -d.P+dot(d.g[6:9],d.z[6:9])
    errors = (; pressure=err(r.pressure,d.P),omega=err(r.omega,-d.P),rho=err(r.rho_norm,sum(d.g[6:8])/(3rho0)),
        entropy=err(r.entropy,d.g[9]),energy=err(r.energy,energy),masses=err(r.masses,mass(m,d.z)),
        mu=err(r.mu_vec,d.z[6:8]))
    bulk = mode isa Models.FixedMu ? bulk_check(m,r,T,mu,xi,d) : nothing
    return (; residual=r.residual_norm,reference_residual=d.residual,errors,bulk,
        mass_u=r.masses[1],omega=r.omega,branch_shift=maximum(abs,y-d.z))
end
function emit(f,id)
    result = try
        f()
    catch e
        e isa InterruptException && rethrow()
        (;failed=sprint(showerror,e))
    end
    println(JSON3.write((;id,result...)))
    flush(stdout)
end
function run_checks()
    for xi in (0.,-.3,.4), mode in (Models.FixedMu(),Models.FixedRho(.5),Models.FixedAsymmetricRho(.5,1.,0.),
            Models.FixedMuBConservedCharges(300/h),Models.FixedEntropy(1.5),Models.FixedSigma(18.))
        emit("$(nameof(typeof(mode)))/$xi") do
            check(model,mode,160/h,90/h,xi)
        end
    end
    for (T,mu) in ((125.06991551,300.),(120.,308.),(131.03125,291.19540870457),(100.,400.)),
            (name,seed) in (("hadron",Models.HADRON_SEED_5),("quark",Models.QUARK_SEED_5))
        emit("branch/$T/$name") do
            check(model,Models.FixedMu(),T/h,mu/h,T==125.06991551 ? -.01 : 0.;seed)
        end
    end
    for xi in (-.3,0.,.4)
        emit("cutoff/$xi") do
            y = [-1.,-1.1,-2.,.45,.37,.4,.4,.4,200/h]
            vals = map((10.,25.)) do cutoff
                m = Models.PNJLModel(merge(model.consts,(;thermal_p_max_inv_fm=cutoff)))
                pressure(m,y,xi)
            end
            inf = -Models.omega(model,y[1:5],y[9],y[6:8];xi,thermo_quadrature_policy=:rs_reduced_adaptive)
            (;finite_10=vals[1],finite_25=vals[2],infinite=inf,err10=err(vals[1],inf),err25=err(vals[2],inf))
        end
    end
end
run_checks()
