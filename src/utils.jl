## Update set of active sets
function update_ASs(ASs::BitMatrix, AS::BitVector)
    (m,n) = size(ASs);
    n==0 && return AS[:,:]
    AS_found = 0;
    for j in 1:n
        AS_found = 1;
        for i in 1:m
            if (AS[i] != ASs[i,j])
                AS_found=0;
                break
            end
        end
        AS_found == 1 && break
    end

    return AS_found == 0 ? [ASs AS] : ASs
end

function get_unique_ASs(part::Vector{Region})
    N = length(part)
    N==0 && return
    ASs_unique = part[1].ASs[:,end:end];
    for i = 2:N
        ASs_unique = update_ASs(ASs_unique,part[i].ASs[:,end])
    end
    return ASs_unique
end

## Check containment in partition
function pointlocation(th::Vector{Float64}, partition::Vector{Region};eps_gap=0.0,terminate_early=false)
    inds = Int[]
    for (i,r) in enumerate(partition)
        if contains(r.Ath,r.bth,th;tol=eps_gap)
            push!(inds,i)
            terminate_early && break
        end
    end
    return inds
end

## updateLDLadd
# This avoid some vcat/hcat that are currently done in DAQP.jl's version
# Pivots below sing_tol are set to zero, i.e., the working set is singular
function updateLDLadd(L,D,b,bet;precision=Float64,sing_tol=1e-9)
    k = length(b);
    Ln = zeros(Float64,k+1,k+1); # (entries for zero pivots are not set below)
    Dn = Array{Float64}(undef,k+1);
    Dn[1:end-1] .= D
    @inbounds begin
        Ln[1:k,1:k] = L
        Ln[k+1,k+1] = 1
        if(isempty(D))
            Dn[end] = bet
            return Ln,Dn
        end
        ldiv!(UnitLowerTriangular(L),b)
        d = bet
        for i = 1:k
            D[i]>sing_tol && (Ln[k+1,i] = b[i]/D[i]);
            d -= D[i]*Ln[k+1,i]^2
        end
        (d<sing_tol) && (d = 0)
    end
    Dn[end] = d
    return Ln,Dn
end

## Generate random mpQP
function generate_mpQP(n,m,nth;double_sided=true)
    M = randn(n,n)
    H = M*M'
    f = randn(n,1)
    f_theta = randn(n,nth)
    A = randn(m,n)
    b = [rand(m,1);rand(m,1)]
    F0 = randn(n,nth); # The point F0*th will be primal feasible
    if(double_sided)
        W =[A;-A]*(-F0);
        bounds_table = [collect(m+1:2m);collect(1:m)]
        senses = zeros(Cint,2m)
        mpQP = MPQP(H,f,f_theta,zeros(0,0),
                    [A;-A],b,W,bounds_table,senses)
    else
        W =A*(-F0);
        bounds_table = collect(1:m)
        senses = zeros(Cint,m)
        mpQP = MPQP(H,f,f_theta,zeros(0,0),
                    A,b[1:m,:],W,bounds_table,senses)
    end

    P_theta = (A = zeros(nth,0), b=zeros(0), ub=ones(nth),lb=-ones(nth),F0=F0)

    return mpQP,P_theta
end
## Merged certify (LP)
function merged_certify(prob::DualLPCertProblem,P_theta,AS0,opts)
    opts.storage_level=0
    opts.store_ASs=true
    part,max_iter,~,ASs,~,ASs_state = certify(prob,P_theta,AS0,opts);
    nth = length(P_theta.ub);

    exp_sol = []
    inds_constr = collect(1:size(ASs,1))
    # Compute regions
    for j = 1:size(ASs,2)
        AS = ASs[:,j]
        x = prob.d[:,AS]/(prob.M[AS,:]')
        μ=prob.d[:,.!AS]-x*(prob.M[.!AS,:])'
        Ath = [P_theta.A I(nth) -I(nth) -μ[1:end-1,:]];
        ϵp = isempty(opts.primal_tols) ? opts.eps_primal : opts.primal_tols[.!AS]
        bth = [P_theta.b;P_theta.ub;P_theta.lb; μ[end,:].+ϵp];
        AS_int = inds_constr[AS];
        push!(exp_sol,(x=x,Ath=Ath,bth=bth, state=ASs_state[j]))
    end
    return exp_sol
end

## Default overflow handle
function default_overflow_handle(S::Vector{Region}, prob::CertProblem, ws::CertWorkspace,opts::CertSettings)
    println();
    @warn("Reached output limit ($(opts.output_limit) regions)\nUsing default overflow handle -> Flushing output stack")
    empty!(ws.F)
    ws.N_fin = 0
    return certify(S,prob,ws,opts)
end
## Run a single iteration parametric iteration
#  store everything in the same stack
function step(prob::DualLPCertProblem,region::Region,opts::CertSettings,ws::CertWorkspace,S::Vector{Region})
    parametric_AS_iteration(prob,region,opts,ws,S)
    if opts.store_regions
        for region in S
            region.Ath= [ws.Ath[:,1:region.start_ind] region.Ath];
            region.bth= [ws.bth[1:region.start_ind]; region.bth];
            region.start_ind=0;
        end
    end
    return [S;ws.F]
end
## Compute explicit solution for region
function explicit_solution(region, prob::DualCertProblem; compact = false)
    U = region.Lam*prob.M[:,region.AS]'
    X = (U+prob.V')/prob.R.L
    Q = U'*U+prob.mVV;
    if(compact)
        return X,Q
    else# Fx, Gx, Ax, Bx, Cx
        return X[1:end-1,:]', X[end,:],
        Q[1:end-1,1:end-1], Q[end,1:end-1], Q[end,end]
    end
end

function explicit_solution(region, prob::DualLPCertProblem; compact = false)
    X = prob.d[:,region.AS]/(prob.M[region.AS,:]')
    fX = X*prob.f
    Q = zeros(prob.n_theta+1,prob.n_theta+1)
    Q[:,end] = fX
    Q[end,:] = fX
    if(compact)
        return X,Q
    else# Fx, Gx, Ax, Bx, Cx
        return X[1:end-1,:]', X[end,:],
        Q[1:end-1,1:end-1], Q[end,1:end-1], Q[end,end]
    end
end
## Materializing region
function materialize_region!(region::Region, ws::CertWorkspace)
    if region.start_ind != 0
        region.Ath = [ws.Ath[:,1:region.start_ind] region.Ath];
        region.bth = [ws.bth[1:region.start_ind]; region.bth];
        region.start_ind = 0;
    end
end

function materialize_regions!(regions::Vector{Region}, ws::CertWorkspace)
    for region in regions
        materialize_region!(region,ws)
    end
end

## Rebuild stored ASs
function rebuild_stored_ASs(part::Vector{Region}, prob::CertProblem, opts::CertSettings)
    opts.store_ASs || return falses(0,0), State[]
    n_constr = length(prob.bounds_table)
    ASs = falses(n_constr,0)
    ASs_state = State[]
    for region in part
        AS_bool = falses(n_constr)
        AS_bool[region.AS] .= true
        n_prev = size(ASs,2)
        ASs = update_ASs(ASs,AS_bool)
        if(size(ASs,2) > n_prev)
            push!(ASs_state,region.state)
        end
    end
    return ASs, ASs_state
end

