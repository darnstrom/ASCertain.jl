# Multi-parametric quadratic program
mutable struct MPQP
    H::Matrix{Float64}
    f::Matrix{Float64}
    f_theta::Matrix{Float64}
    H_theta::Matrix{Float64}

    A::Matrix{Float64}
    b::Matrix{Float64}
    W::Matrix{Float64}

    bounds_table::Vector{Int64}
    senses::Vector{Cint}
    MPQP()=new()
    MPQP(H,f,f_theta,H_theta,
         A,b,W,bounds_table=Int64[],senses=Cint[]) =new(H,f,f_theta,H_theta,A,b,W,bounds_table,senses)
end

abstract type CertProblem{T<:Real} end
abstract type AbstractRegion end
# DualCertProblem
struct DualCertProblem{T} <: CertProblem{T}
    MM::Matrix{T}
    M::Matrix{T}
    d::Matrix{Float64}
    n_theta::Int64
    n::Int64
    bounds_table::Vector{Int64}
    senses::Vector{Cint}
    R::Cholesky
    V::Matrix{T}
    mVV::Matrix{T}
end

# DualLPCertProblem
struct DualLPCertProblem{T} <: CertProblem{T}
    f::Vector{T}
    M::Matrix{T}
    d::Matrix{Float64}
    n_theta::Int64
    n::Int64
    bounds_table::Vector{Int64}
    senses::Vector{Cint}
end

const EQUALITY = Cint(DAQP.ACTIVE | DAQP.IMMUTABLE)

# Rewrite bl + W θ ≤ [x[1:ms]; A x] ≤ bu + W θ, where ms = length(bu)-size(A,1), to the form A x ≤ b + W θ.
# Row i is the upper bound of constraint i, and row length(bu)+i is its lower bound
function singlesided(mpQP)
    hasproperty(mpQP,:bu) || return mpQP
    bu,bl,W = vec(mpQP.bu),vec(mpQP.bl),mpQP.W
    m,n = length(bu),size(mpQP.A,2)
    A = [Matrix{Float64}(I,m-size(mpQP.A,1),n); mpQP.A]
    senses = hasproperty(mpQP,:senses) && !isempty(mpQP.senses) ? Vector{Cint}(mpQP.senses) : zeros(Cint,m)
    senses[bu .== bl] .|= EQUALITY
    senses = [senses;senses]
    senses[[bu;-bl] .>= 1e20] .= DAQP.IMMUTABLE # Ignored
    return MPQP(mpQP.H,mpQP.f[:,:],mpQP.f_theta,zeros(0,0),[A;-A],[bu;-bl][:,:],[W;-W],[m+1:2m;1:m],senses)
end

function setup_certproblem(mpQP;normalize=true)
    mpQP = singlesided(mpQP)
    isQP = hasproperty(mpQP,:H) && !isempty(mpQP.H) && norm(mpQP.H) > 1e-14

    if hasproperty(mpQP,:f_theta)
        f_theta = mpQP.f_theta 
    elseif hasproperty(mpQP,:F)
        f_theta = mpQP.F
    end

    if hasproperty(mpQP,:W)
        W = mpQP.W
    elseif hasproperty(mpQP,:B)
        W = mpQP.B
    end

    if(isQP) # QP
        R = cholesky((mpQP.H+mpQP.H')/2)
        M = mpQP.A/R.U
        V = (R.L)\[f_theta mpQP.f]
        d = [W mpQP.b] + M*V
    else #LP
        M = mpQP.A[:,:]
        d = [W mpQP.b]
    end
    d = d'[:,:]# Col major...
    if(normalize)
        # Normalize
        norm_factor = 0
        for i in 1:size(M,1)
            norm_factor = norm(M[i,:],2)
            if(norm_factor < 1e-14)
                error("Singular row in problem problem description. Make sure A does not contain any zero rows.")
            end
            M[i,:]./=norm_factor
            d[:,i]./=norm_factor
        end
    end
    nth= size(d,1)-1
    if(!hasfield(typeof(mpQP),:bounds_table) || isempty(mpQP.bounds_table))
        bounds_table = collect(1:length(mpQP.b))
    else
        bounds_table = copy(mpQP.bounds_table)
    end

    if(!hasfield(typeof(mpQP),:senses) || isempty(mpQP.senses))
        senses = zeros(Cint,length(mpQP.b))
    else
        senses = copy(mpQP.senses)
    end
    if(isQP)
        return DualCertProblem(M*M', M'[:,:], d, nth, length(mpQP.f), bounds_table, senses,
                               R, V, -V'*V)
    else
        any(senses .& EQUALITY .== EQUALITY) && error("Equality constraints are not supported for LPs")
        return DualLPCertProblem(mpQP.f[:], M, d, nth, length(mpQP.f), bounds_table, senses)
    end
end

mutable struct Region <:AbstractRegion
    IS::BitVector
    AS::Vector{Int64}
    Ath::Matrix{Float64}
    bth::Vector{Float64}
    state::State
    iter::Int64
    start_ind::Int64
    add_ind:: Int64
    reuse_ind::Int64
    n_siblings::Int32
    Lam::Matrix{Float64}
    ASs::BitMatrix
    L::Matrix{Float64}
    D::Vector{Float64}
    feas_cons::BitVector
    chebyball::Tuple{Vector{Float64},Float64}
    kappa::Dict{Symbol,Any}
    witness::Vector{Float64} # A point in the region (empty if unknown)
    box::Matrix{Float64} # Bounding box [lb ub] of the region (empty if unknown, see update_box!)
    box_m::Int64 # box accounts for the first box_m constraints of the region in the workspace
    warm_WS::Vector{Int64} # Optimal working set of the latest region LDP on its path (see warm_start!)
end

function Region(AS::Vector{Int64},A::Matrix{Float64},b::Vector{Float64},prob::DualCertProblem;sing_tol=1e-9)
    n_constr=size(prob.M,2)
    nth= size(A,1)
    # Create initial L and D
    L = zeros(eltype(prob.M),0,0)
    D = zeros(eltype(prob.M),0)
    for (k,ind) in enumerate(AS)
        m = prob.M[:,ind]
        L,D=updateLDLadd(L,D,prob.M[:,AS[1:k-1]]'*m,m'*m;sing_tol)
        k > prob.n && (D[end] = 0) # (see region_add_constraint)
    end
    IS = trues(n_constr)
    IS[AS] .= false
    # Create initial lambda (constant)
    Lam = zeros(nth+1,length(AS))
    Lam[end,:] .=1
    return Region(IS,AS,A,b,REMOVE,1,0,0,0,-1,Lam,
                  falses(n_constr,0),L,D,falses(n_constr),(zeros(0),NaN),Dict(),zeros(0),zeros(0,0),0,Int64[])
end


Base.@kwdef mutable struct CertSettings
    eps_primal::Float64 = 1e-6
    # Primal tolerance for each (normalized) constraint, instead of eps_primal (empty: eps_primal is used for all).
    # DAQP in C uses eps_primal/||M_i||, where M_i is row i of A/R (H = R'R) before the normalization (see daqp_c_settings)
    primal_tols::Vector{Float64} = Float64[]
    eps_dual::Float64 = 0
    eps_zero::Float64 = 1e-10
    sing_tol::Float64 = 1e-9 # Pivots below this are zero, i.e., the working set is singular (daqp_jl: 1e-9, DAQP in C: 3.7e-11)
    c_factorization::Bool = false # Update the factorization of the working set with the C code in DAQP (which might reorder the working set)
    # DAQP in C refactorizes the working set at the optimum (which takes an iteration) if a pivot is below this and there are
    # more than two active constraints (C: 1e-9, but never in branch and bound. 0: never)
    refactor_tol::Float64 = 0
    eps_gap::Float64  = 1e-6
    eps_cheby::Float64  = 1e-14
    verbose::Int8 = 2
    iter_limit::Int64  = 1e3
    storage_level::Int8 = 1
    compute_flops::Bool = false
    store_ASs::Bool = false
    max_constraints::Int64 = 1000
    delta_lam::Float64 = 0
    delta_mu::Float64 = 0
    delta_alpha::Float64 =0
    rm_callbacks::Vector{Function} = Function[]
    add_callbacks::Vector{Function} = Function[]
    termination_callbacks::Vector{Function} = Function[]
    pop_callbacks::Vector{Function} = Function[]
    conditioned_callbacks::Vector{Tuple{Function,Function}} = Tuple{Function, Function}[]
    prune_subsequences::Bool = false
    compute_chebyball::Bool = false
    store_regions::Bool = true
    minrep_regions::Bool = false
    output_limit::Int64= 1e14
    overflow_handle::Function = ASCertain.default_overflow_handle
    daqp_settings = Dict{Symbol,Any}()
    distributed_region_factor::Int64 = 100
    distributed_batch_size::Int64 = 1 # (unused)
    distributed_time_budget::Float64 = 0.5 # A distributed task that runs longer (seconds) returns its remaining regions for redistribution
    use_witnesses::Bool = true # Use known points/bounds to avoid feasibility LPs
    use_region_box::Bool = true # Bound each region by a box (interval propagation) for the bound test (requires use_witnesses)
    warm_start_ldp::Bool = true # Start each feasibility LDP from the optimal working set of the current region
    box_tightening_threshold::Int64 = 0 # Tighten the box of a region with 2n_θ LDPs if at least this many candidates are not decided by it (0: never)
end

"""
    opts = daqp_c_settings(mpQP; primal_tol=1e-6, kwargs...)

Settings for certifying the C implementation of DAQP (with default settings) for the QP `mpQP`. The default `CertSettings`
instead correspond to the Julia implementation `daqp_jl`, which has other tolerances and does not scale the primal tolerance
with the normalization of the constraints. Other settings in `CertSettings` can be given as keyword arguments.
"""
function daqp_c_settings(mpQP; primal_tol=1e-6, kwargs...)
    mpQP = singlesided(mpQP)
    R = cholesky((mpQP.H+mpQP.H')/2)
    primal_tols = [primal_tol/norm(m) for m in eachrow(mpQP.A/R.U)]
    return CertSettings(;eps_primal=primal_tol, primal_tols, eps_dual=1e-12, eps_zero=1e-11, sing_tol=3.7e-11,
                        c_factorization=true, refactor_tol=1e-9, kwargs...)
end

# Workspace for updating the factorization of the working set with the C code in DAQP (see cfactorization.jl)
struct CFactorization
    work::Vector{DAQPBase.Workspace}
    M::Matrix{Float64} # (n x m, i.e., the rows are stored consecutively, as in DAQP)
    sense::Vector{Cint}
    L::Vector{Float64} # Packed rows, including the unit diagonal
    D::Vector{Float64}
    lam::Vector{Float64}
    WS::Vector{Cint}
    scratch::Matrix{Float64} # lam_star, xldl, zldl, u
    settings::Vector{DAQP.DAQPSettings}
end

mutable struct CertWorkspace
    Ath::Matrix{Float64}
    bth::Vector{Float64}
    bth_lower::Vector{Float64}
    sense_feasibility::Vector{Cint}
    F::Vector{Region}
    iter_max::Int64
    N_fin::Int64
    m::Int64
    DAQP_workspace::Ptr{DAQPBase.Workspace}
    max_radius::Float64
    ASs::BitMatrix
    ASs_state::Vector{State}
    lp_count::Int64
    bin::Dict{Any,Any}
    theta_lb::Vector{Float64}
    theta_ub::Vector{Float64}
    node_lb::Vector{Float64} # Bounding box of the region that is currently processed
    node_ub::Vector{Float64}
    witnesses::Matrix{Float64} # Pool of points that satisfy ws.Ath[:,1:ws.m]'θ ≤ ws.bth[1:ws.m]
    n_witness::Int64
    i_witness::Int64
    daqp_u::Vector{Float64} # Solution of the latest LDP solved by DAQP
    daqp_primal_tol::Ptr{Cdouble}
    warm_start::Bool # Warm start the LDPs (see warm_start!)
    n_regions::Int64 # Number of processed regions (identifies the current region)
    warm_key::Tuple{Int64,Int64} # (region, number of constraints) that warm_WS belongs to
    warm_WS::Vector{Int64} # Optimal working set of the current region
    warm_hint::Vector{Int64} # warm_WS of the current region (inherited, updated in place by warm_start!)
    factorization::Union{Nothing,CFactorization} # Used if opts.c_factorization
end


struct QP
    H::Matrix{Float64}
    f::Vector{Float64}
    A::Matrix{Float64}
    b::Vector{Float64}
    senses::Vector{Cint}
end

function QP(mpQP, theta::Vector{Float64})
    mpQP = singlesided(mpQP)
    return QP(mpQP.H,mpQP.f[:,1]+mpQP.f_theta*theta,mpQP.A,mpQP.b[:,1]+mpQP.W*theta,mpQP.senses) # TODO, refine f and b as vectors in LMPC...
end
