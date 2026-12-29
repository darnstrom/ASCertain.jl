## Updates of the LDL' factorization of M_AS*M_AS' with the C code in DAQP (daqp_add_constraint and daqp_remove_constraint),
# including the reordering of the working set for improved numerics (daqp_pivot_last). The factorization does not depend on θ.
# The memory of the C workspace is owned by the arrays in CFactorization (nothing is allocated in C).

function CFactorization(prob::DualCertProblem,sing_tol::Float64;sense=zeros(Cint,0),bnb=false)
    n,m = size(prob.M)
    ldp = isnothing(prob.c_ldp) ? CLDP(0,prob.M,zeros(0),ones(m),collect(1:m),ones(Int64,m)) : prob.c_ldp
    m_ldp = ldp.ms+size(ldp.M,2)
    settings = Vector{DAQP.DAQPSettings}(undef,1)
    ccall((:daqp_default_settings,DAQP.libdaqp),Cvoid,(Ptr{DAQP.DAQPSettings},),settings)
    f = CFactorization(Vector{DAQP.Workspace}(undef,1),ldp,isempty(sense) ? zeros(Cint,m_ldp) : sense,zeros(((n+1)*(n+2))÷2),
                       zeros(n+1),zeros(n+1),zeros(Cint,n+1),zeros(n+1,4),settings,zeros(Cint,bnb ? 64 : 0))
    GC.@preserve f begin
        p = pointer(f.work)
        ccall(:memset,Ptr{Cvoid},(Ptr{Cvoid},Cint,Csize_t),p,0,sizeof(DAQP.Workspace))
        set_field!(f,:n,n); set_field!(f,:m,m_ldp); set_field!(f,:ms,ldp.ms)
        set_field!(f,:M,pointer(ldp.M)); set_field!(f,:sense,pointer(f.sense))
        isempty(ldp.Rinv) || set_field!(f,:Rinv,pointer(ldp.Rinv))
        set_field!(f,:L,pointer(f.L)); set_field!(f,:D,pointer(f.D))
        set_field!(f,:lam,pointer(f.lam)); set_field!(f,:WS,pointer(f.WS))
        for (k,name) in enumerate((:lam_star,:xldl,:zldl,:u))
            set_field!(f,name,pointer(f.scratch,(k-1)*(n+1)+1))
        end
        set_field!(f,:settings,pointer(f.settings))
        bnb && set_field!(f,:bnb,pointer(f.bnb))
        unsafe_store!(Ptr{Cdouble}(pointer(f.settings)+field_offset(DAQP.DAQPSettings,:sing_tol)),sing_tol)
    end
    return f
end

# In branch and bound, the first n_clean constraints in the working set are never reordered (nor two constraints with
# DAQP.BINARY in sense). n_clean is a field in DAQPBnB (after two pointers and an int with padding, a pointer and an int)
set_n_clean!(f::CFactorization,n) = (f.bnb[12] = n)

field_offset(T,name) = fieldoffset(T,Base.fieldindex(T,name))
function set_field!(f::CFactorization,name::Symbol,val)
    T = fieldtype(DAQP.Workspace,name)
    GC.@preserve f unsafe_store!(Ptr{T}(pointer(f.work)+field_offset(DAQP.Workspace,name)),convert(T,val))
end

# Load the factorization of a working set, where lam is used to keep track of the order of the constraints
function load!(f::CFactorization,AS,L,D)
    id, sgn = f.ldp.id, f.ldp.sgn
    k = 0
    @inbounds for i in 1:length(AS)
        ci, si = id[AS[i]], sgn[AS[i]]
        f.WS[i], f.D[i], f.lam[i] = ci-1, D[i], i
        f.sense[ci] |= DAQP.ACTIVE
        for j in 1:i; f.L[k+=1] = si*sgn[AS[j]]*L[i,j]; end
    end
    set_field!(f,:n_active,length(AS))
    set_field!(f,:reuse_ind,0)
    set_field!(f,:sing_ind,-1)
end

# Returns AS, L, D, and the order of the constraints relative to rows (the working set, followed by a new constraint)
# A singular working set is marked with a last pivot that is below sing_tol
function unload!(f::CFactorization,rows)
    work = f.work[1]
    n_active = Int(work.n_active)
    order = Int[f.lam[i] for i in 1:n_active]
    AS = rows[order]
    L, D = zeros(n_active,n_active), f.D[1:n_active]
    sgn = f.ldp.sgn
    k = 0
    @inbounds for i in 1:n_active
        si = sgn[AS[i]]
        for j in 1:i-1; L[i,j] = si*sgn[AS[j]]*f.L[k+=1]; end
        k += 1
        L[i,i] = 1
        f.sense[f.ldp.id[AS[i]]] &= ~Cint(DAQP.ACTIVE)
    end
    # Singular since there are more than n active constraints, but with a pivot that is nonzero due to rounding errors
    n_active > 0 && work.sing_ind == n_active-1 && D[end] >= f.settings[1].sing_tol && (D[end] = 0)
    return AS, L, D, order
end

function c_add(f::CFactorization,AS,L,D,ind)
    load!(f,AS,L,D)
    GC.@preserve f ccall((:daqp_add_constraint,DAQP.libdaqp),Cvoid,(Ptr{DAQP.Workspace},Cint,Cdouble),
                         pointer(f.work),f.ldp.id[ind]-1,length(AS)+1)
    return unload!(f,[AS;ind])
end

function c_remove(f::CFactorization,AS,L,D,rm_ind)
    load!(f,AS,L,D)
    GC.@preserve f ccall((:daqp_remove_constraint,DAQP.libdaqp),Cvoid,(Ptr{DAQP.Workspace},Cint),pointer(f.work),rm_ind-1)
    return unload!(f,AS)
end

# Let the C code in DAQP form the LDP of mpQP (which does not depend on θ, except for the bounds)
function setup_c_ldp(mpQP)
    H,A = Matrix{Float64}(mpQP.H),Matrix{Float64}(mpQP.A)
    if(hasproperty(mpQP,:bu))
        m = length(mpQP.bu)
        id,sgn = [1:m;1:m],[ones(Int64,m);-ones(Int64,m)]
    else
        m = length(mpQP.b)
        id,sgn = collect(1:m),ones(Int64,m)
        if(size(A,1) == m && hasproperty(mpQP,:bounds_table) && !isempty(mpQP.bounds_table))
            # Rows for the upper and lower bound of the same constraint
            for (i,j) in enumerate(mpQP.bounds_table)
                j < i && mpQP.bounds_table[j] == i && @views(A[i,:] == -A[j,:]) && ((id[i],sgn[i]) = (j,-1))
            end
            rows = findall(id .== 1:m)
            A,id,m = A[rows,:],indexin(id,rows),length(rows)
        end
    end
    mg,n = size(A)
    d = DAQP.Model()
    exitflag = DAQP.setup(d,H,zeros(n),A,fill(1.0,m),fill(-1.0,m),zeros(Cint,m))[1]
    (exitflag < 0 || d.work == C_NULL) && return nothing
    GC.@preserve d begin
        work = unsafe_load(Ptr{DAQP.Workspace}(d.work))
        (work.n != n || work.m != m || work.ms != m-mg || work.M == C_NULL || work.scaling == C_NULL) && return nothing
        M = copy(unsafe_wrap(Array,work.M,(n,mg)))
        Rinv = work.Rinv == C_NULL ? zeros(0) : copy(unsafe_wrap(Array,work.Rinv,(n*(n+1))÷2))
        scaling = copy(unsafe_wrap(Array,work.scaling,m))
    end
    return CLDP(m-mg,M,Rinv,scaling,id,sgn)
end

# The rows of the certification problem
function expand_rows(ldp::CLDP,n)
    M_bounds = zeros(ldp.ms,n)
    for i in 1:ldp.ms
        isempty(ldp.Rinv) ? (M_bounds[i,i] = 1) : (M_bounds[i,i:n] = ldp.Rinv[(1:n-i+1) .+ ((i-1)*(2n-i+2))÷2])
    end
    return ldp.sgn.*[M_bounds;ldp.M'][ldp.id,:]
end

# Workspace for the factorization in C (nothing if the factorization in Julia is used)
function c_factorization(ws,prob::DualCertProblem,opts)
    opts.c_factorization || return nothing
    f = ws.factorization
    if isnothing(f) || f.ldp.M !== (isnothing(prob.c_ldp) ? prob.M : prob.c_ldp.M) || f.settings[1].sing_tol != opts.sing_tol
        f = ws.factorization = CFactorization(prob,opts.sing_tol)
    end
    return f
end

c_factorization(ws,prob::CertProblem,opts) = nothing # (LPs)

# Factorize a working set from scratch. The equality constraints are activated first, followed by the other constraints in AS
# until one is linearly dependent on the previous ones, which is dropped together with the remaining ones (as in DAQP).
# dependent_equality(WS,L,D) is called for each equality constraint that is linearly dependent on the previous ones
function activate_constraints(AS::Vector{Int64},prob::DualCertProblem,opts;dependent_equality=(WS,L,D)->nothing)
    eqs = equality_rows(prob)
    AS = [i for i in AS if prob.senses[i]&EQUALITY != EQUALITY]
    f = opts.c_factorization ? CFactorization(prob,opts.sing_tol) : nothing
    # DAQP in C activates the constraints in order (irrespective of if the upper or lower bound is active)
    isnothing(f) || sort!(AS,by=i->(prob.senses[i]&DAQP.IMMUTABLE == 0, min(i,prob.bounds_table[i])))
    WS, L, D = Int64[], zeros(0,0), zeros(0)
    for (k,i) in enumerate([eqs;AS])
        if(isnothing(f))
            Li,Di = updateLDLadd(L,D,prob.M[:,WS]'*prob.M[:,i],dot(view(prob.M,:,i),view(prob.M,:,i));opts.sing_tol)
            length(Di) > prob.n && (Di[end] = 0) # (see region_add_constraint)
            WSi = [WS;i]
        else
            WSi,Li,Di = c_add(f,WS,L,D,i)
        end
        if(Di[end] < opts.sing_tol)
            k > length(eqs) && break
            dependent_equality(WSi,Li,Di)
        else
            WS,L,D = WSi,Li,Di
        end
    end
    return WS,L,D
end

function initial_region(AS::Vector{Int64},A,b,prob::DualCertProblem,opts)
    WS,L,D = activate_constraints(AS,prob,opts;
                                  dependent_equality=(WS,L,D)->check_dependent_equality(WS,L,D,A,b,prob,opts.eps_primal))
    region = Region(Int64[],A,b,prob)
    region.AS, region.L, region.D = WS, L, D
    region.IS[WS] .= false
    region.Lam = [zeros(size(A,1),length(WS)); ones(1,length(WS))]
    return region
end
initial_region(AS,A,b,prob::CertProblem,opts) = Region(AS,A,b,prob;opts.sing_tol)

# Error if the last constraint in WS, which is linearly dependent on the others, is not implied by them for all θ
function check_dependent_equality(WS,L,D,A,b,prob,tol)
    p = DAQP.compute_singulardirection(L,D,length(D))
    T = prob.d[:,WS].*p'
    nth = size(A,1)
    ub,lb = b[1:nth],-b[nth+1:2nth] # (the first constraints of the initial region)
    r = vec(sum(T,dims=2))
    r_max = abs(dot(r[1:nth],(ub+lb)/2)+r[end])+dot(abs.(r[1:nth]),(ub-lb)/2)
    r_max <= tol*(1+sum(abs,view(T,nth+1,:))) && return
    error("Equality constraint $(WS[end]) is linearly dependent on the other ones, but not implied by them for all θ (the QP is infeasible for almost all θ)")
end
