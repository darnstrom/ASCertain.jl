## Updates of the LDL' factorization of M_AS*M_AS' with the C code in DAQP (daqp_add_constraint and daqp_remove_constraint),
# including the reordering of the working set for improved numerics (daqp_pivot_last). The factorization does not depend on θ.
# The memory of the C workspace is owned by the arrays in CFactorization (nothing is allocated in C).

function CFactorization(prob::DualCertProblem,sing_tol::Float64)
    n,m = size(prob.M)
    senses = [s & DAQP.IMMUTABLE for s in prob.senses]
    settings = Vector{DAQP.DAQPSettings}(undef,1)
    ccall((:daqp_default_settings,DAQP.libdaqp),Cvoid,(Ptr{DAQP.DAQPSettings},),settings)
    f = CFactorization(Vector{DAQP.Workspace}(undef,1),prob.M,senses,zeros(((n+1)*(n+2))÷2),zeros(n+1),zeros(n+1),
                       zeros(Cint,n+1),zeros(n+1,4),settings)
    GC.@preserve f begin
        p = pointer(f.work)
        ccall(:memset,Ptr{Cvoid},(Ptr{Cvoid},Cint,Csize_t),p,0,sizeof(DAQP.Workspace))
        set_field!(f,:n,n); set_field!(f,:m,m)
        set_field!(f,:M,pointer(f.M)); set_field!(f,:sense,pointer(f.sense))
        set_field!(f,:L,pointer(f.L)); set_field!(f,:D,pointer(f.D))
        set_field!(f,:lam,pointer(f.lam)); set_field!(f,:WS,pointer(f.WS))
        for (k,name) in enumerate((:lam_star,:xldl,:zldl,:u))
            set_field!(f,name,pointer(f.scratch,(k-1)*(n+1)+1))
        end
        set_field!(f,:settings,pointer(f.settings))
        unsafe_store!(Ptr{Cdouble}(pointer(f.settings)+field_offset(DAQP.DAQPSettings,:sing_tol)),sing_tol)
    end
    return f
end

field_offset(T,name) = fieldoffset(T,Base.fieldindex(T,name))
function set_field!(f::CFactorization,name::Symbol,val)
    T = fieldtype(DAQP.Workspace,name)
    GC.@preserve f unsafe_store!(Ptr{T}(pointer(f.work)+field_offset(DAQP.Workspace,name)),convert(T,val))
end

# Load the factorization of a working set, where lam is used to keep track of the order of the constraints
function load!(f::CFactorization,AS,L,D)
    k = 0
    @inbounds for i in 1:length(AS)
        f.WS[i], f.D[i], f.lam[i] = AS[i]-1, D[i], i
        f.sense[AS[i]] |= DAQP.ACTIVE
        for j in 1:i; f.L[k+=1] = L[i,j]; end
    end
    set_field!(f,:n_active,length(AS))
    set_field!(f,:reuse_ind,0)
    set_field!(f,:sing_ind,-1)
end

# Returns AS, L, D, and the order of the constraints (where a new constraint has the largest index)
# A singular working set is marked with a last pivot that is below sing_tol
function unload!(f::CFactorization)
    work = f.work[1]
    n_active = Int(work.n_active)
    AS = Int[f.WS[i]+1 for i in 1:n_active]
    L, D = zeros(n_active,n_active), f.D[1:n_active]
    k = 0
    @inbounds for i in 1:n_active
        for j in 1:i-1; L[i,j] = f.L[k+=1]; end
        k += 1
        L[i,i] = 1
        f.sense[AS[i]] &= ~Cint(DAQP.ACTIVE)
    end
    # Singular since there are more than n active constraints, but with a pivot that is nonzero due to rounding errors
    n_active > 0 && work.sing_ind == n_active-1 && D[end] >= f.settings[1].sing_tol && (D[end] = 0)
    return AS, L, D, Int[f.lam[i] for i in 1:n_active]
end

function c_add(f::CFactorization,AS,L,D,ind)
    load!(f,AS,L,D)
    GC.@preserve f ccall((:daqp_add_constraint,DAQP.libdaqp),Cvoid,(Ptr{DAQP.Workspace},Cint,Cdouble),
                         pointer(f.work),ind-1,length(AS)+1)
    return unload!(f)
end

function c_remove(f::CFactorization,AS,L,D,rm_ind)
    load!(f,AS,L,D)
    f.sense[AS[rm_ind]] &= ~Cint(DAQP.ACTIVE)
    GC.@preserve f ccall((:daqp_remove_constraint,DAQP.libdaqp),Cvoid,(Ptr{DAQP.Workspace},Cint),pointer(f.work),rm_ind-1)
    return unload!(f)
end

# Workspace for the factorization in C (nothing if the factorization in Julia is used)
function c_factorization(ws,prob::DualCertProblem,opts)
    opts.c_factorization || return nothing
    f = ws.factorization
    if isnothing(f) || f.M !== prob.M || f.settings[1].sing_tol != opts.sing_tol
        f = ws.factorization = CFactorization(prob,opts.sing_tol)
    end
    return f
end

c_factorization(ws,prob::CertProblem,opts) = nothing # (LPs)

# Initial region. Equality constraints are activated first, followed by the constraints in AS until one is linearly
# dependent on the previous ones, which is dropped together with the remaining ones (as in DAQP)
function initial_region(AS::Vector{Int64},A,b,prob::DualCertProblem,opts)
    is_equality(i) = prob.senses[i]&EQUALITY == EQUALITY
    # (if both bounds are marked as equality constraints, only the first is activated)
    eqs = [i for (i,j) in enumerate(prob.bounds_table) if is_equality(i) && !(j < i && is_equality(j))]
    AS = filter(!is_equality,AS)
    f = opts.c_factorization ? CFactorization(prob,opts.sing_tol) : nothing
    isnothing(f) || sort!(AS,by=i->min(i,prob.bounds_table[i])) # (DAQP in C activates the constraints in order)

    region = Region(Int64[],A,b,prob)
    for i in [eqs;AS]
        WS,L,D = if isnothing(f)
            WSi = [region.AS;i]
            r = Region(WSi,A,b,prob;opts.sing_tol)
            WSi,r.L,r.D
        else
            c_add(f,region.AS,region.L,region.D,i)
        end
        if(D[end] < opts.sing_tol)
            is_equality(i) && error("Equality constraint $i is linearly dependent on the other equality constraints")
            break
        end
        region.AS,region.L,region.D = WS,L,D
    end
    region.IS[region.AS] .= false
    region.Lam = [zeros(size(A,1),length(region.AS)); ones(1,length(region.AS))]
    return region
end
initial_region(AS,A,b,prob::CertProblem,opts) = Region(AS,A,b,prob;opts.sing_tol)
