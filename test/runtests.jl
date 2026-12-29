using ASCertain
using Distributed
using DAQPBase
const DAQP = DAQPBase
using PolyDAQP
using Test
using LinearAlgebra
using Random

function is_finished(r::Region)
    return(r.state ∈ [ASCertain.OPTIMAL,
                      ASCertain.INFEASIBLE,
                      ASCertain.ITERLIM,
                      ASCertain.UNBOUNDED])
end

# Generate example mpQP
n,m,nth = 5,5,4
mpQP,P_theta = ASCertain.generate_mpQP(n,m,nth)

opts = CertSettings();
opts.verbose=0
opts.compute_flops=true
opts.storage_level=1
opts.compute_chebyball=true
opts.store_ASs=true

@testset "Cold start" begin
    # Run certificatoin
    AS0 = Int64[];
    (part,iter_max,N_fin,ASs, bin) = certify(mpQP,P_theta,AS0;opts);
    # Test for random samples
    N = 1000
    ths = 2*rand(nth,N).-1;

    containment_inds = Int64[];
    diff_iters = zeros(Int64,N);
    for n = 1:N
        th = ths[:,n]
        inds = ASCertain.pointlocation(th,part,eps_gap=opts.eps_gap);
        push!(containment_inds,length(inds))
        if(length(inds)>0)
            x,lam,AS,J,iter = DAQP.daqp_jl(QP(mpQP,th),deepcopy(AS0));
            diff_iters[n] = part[inds[1]].iter-iter;
        end
    end
    @test ~any(containment_inds.==0) # No holes
    @test ~any(containment_inds.>1) # No overlap
    @test sum(abs.(diff_iters))==0 # Agreement with MC simulations

    # Check that analysis is correct in Chebyshev centers
    diff_iters = Int[]
    for p in part
        θ,r = p.chebyball
        θ ∉ Polyhedron(p.Ath,p.bth) && continue # Might be hard to find a point in narrow regions
        x,lam,AS,J,iter = DAQP.daqp_jl(QP(mpQP,θ),deepcopy(AS0));
        push!(diff_iters,p.iter-iter)
    end
    @test sum(abs.(diff_iters))==0

    # Test some utils
    display(part)
    display(part[end])
    @test size(ASs,2) >= size(ASCertain.get_unique_ASs(part),2)

    # Test some other options
    opts.minrep_regions = true
    opts.prune_subsequences = true
    AS0 = Int64[];
    (part_new,iter_max,N_fin,ASs, bin) = certify(mpQP,P_theta,AS0;opts);
    @test length(part_new) < length(part)
    Am,bm = PolyDAQP.minrep(part_new[end].Ath,part_new[end].bth)
    @test length(bm) == length(part_new[end].bth)
    opts.minrep_regions = false
    opts.prune_subsequences = false

end

@testset "Warm start" begin
    # Run certificatoin
    AS0 = Int64[1,2];
    (part,iter_max) = certify(mpQP,P_theta,AS0;opts);
    # Test for random samples
    N = 1000
    ths = 2*rand(nth,N).-1;

    containment_inds = Int64[];
    diff_iters = zeros(Int64,N);
    for n = 1:N
        th = ths[:,n]
        inds = ASCertain.pointlocation(th,part,eps_gap=opts.eps_gap);
        push!(containment_inds,length(inds))
        if(length(inds)>0)
            x,lam,AS,J,iter = DAQP.daqp_jl(QP(mpQP,th),deepcopy(AS0));
            diff_iters[n] = part[inds[1]].iter-iter;
        end
    end
    @test ~any(containment_inds.==0) # No holes
    @test ~any(containment_inds.>1) # No overlap
    @test sum(abs.(diff_iters))==0 # Agreement with MC simulations
end

@testset "Warm start with consecutive removals" begin
    # At least three constraints in AS0 => the choice in the second removal depends on the dual iterate after the first
    A = [-4.0 0 3; -4 3 0; 5 0 0]
    mpQP_r = ASCertain.MPQP(Matrix(1.0I,3,3),zeros(3,1),zeros(3,1),zeros(1,1),
                            A,reshape([15.0,6,-3],3,1),reshape([1.0,0,0],3,1),Int[],zeros(Cint,3))
    P_r = (A=zeros(1,0),b=Float64[],lb=[-1.0],ub=[1.0])
    part,iter_max = certify(mpQP_r,P_r,[1,2,3];opts=CertSettings(verbose=0))
    iter = DAQP.daqp_jl(QP(mpQP_r,[0.0]),[1,2,3])[5]
    @test only(part).AS == [3]
    @test iter_max == only(part).iter == iter == 5
end

# Leaves of a partition with a nonempty interior (Chebyshev radius > 1e-6) and the worst-case number of
# iterations. (Regions that are empty up to the tolerances can differ between equivalent settings,
# since round-off level differences can change decisions there.)
function partition_signature(part)
    leaves = sort([(sort(r.AS),r.iter,r.state) for r in part if PolyDAQP.center(r.Ath,r.bth)[2] > 1e-6])
    return leaves, maximum(r.iter for r in part)
end

@testset "Ties (duplicated constraints)" begin
    # Identical constraints must not lead to overlapping regions
    Random.seed!(1)
    for _ in 1:5
        mpQP,P_theta = ASCertain.generate_mpQP(3,4,2)
        m = length(mpQP.b)
        mpQP = ASCertain.MPQP(mpQP.H,mpQP.f,mpQP.f_theta,mpQP.H_theta,
                              [mpQP.A;mpQP.A],[mpQP.b;mpQP.b],[mpQP.W;mpQP.W],zeros(Cint,0),zeros(Cint,2m))
        for AS0 in (Int64[],[1,2])
            part,_ = certify(mpQP,P_theta,copy(AS0);opts=CertSettings(verbose=0,storage_level=1))
            ninds, diff_iters = Int[], Int[]
            for _ in 1:500
                θ = 2*rand(2).-1
                inds = ASCertain.pointlocation(θ,part)
                push!(ninds,length(inds))
                isempty(inds) && continue
                iter = DAQP.daqp_jl(QP(mpQP,θ),copy(AS0))[5]
                push!(diff_iters,part[inds[1]].iter-iter)
            end
            @test all(ninds .== 1) # No holes or overlaps
            @test all(diff_iters .== 0)
        end
    end
end

@testset "LDL with zero pivot" begin
    L,D = ASCertain.updateLDLadd(ones(1,1),[0.0],[0.5],1.0)
    @test L == [1 0; 0 1]
    @test D == [0.0,1.0]
    # Pivot of about 1e-10 is only zero if it is below sing_tol
    l = sqrt(1-1e-10)
    @test ASCertain.updateLDLadd(ones(1,1),[1.0],[l],1.0)[2][2] == 0
    @test ASCertain.updateLDLadd(ones(1,1),[1.0],[l],1.0;sing_tol=3.7e-11)[2][2] ≈ 1e-10 rtol=1e-4
end

@testset "Singularity tolerance setting" begin
    # Almost parallel constraints (pivot of 1e-10) in the initial working set and when adding a constraint
    A = [1.0 0; 1 1e-5; 0 1]
    mpQP = ASCertain.MPQP([1.0 0;0 1],zeros(2,1),[1.0 0;0 1],zeros(0,0),A,ones(3,1),zeros(3,2))
    prob = ASCertain.setup_certproblem(mpQP)
    Ath,bth = [Matrix(1.0I,2,2) Matrix(-1.0I,2,2)],ones(4)
    for (sing_tol,singular) in ((1e-9,true),(3.7e-11,false))
        R0 = Region([1,2],Ath,bth,prob;sing_tol)
        @test (R0.D[2] == 0) == singular
        R1 = ASCertain.spawn_region(Region([1],Ath,bth,prob;sing_tol),2,Ath,bth,Float64[],prob;sing_tol)
        @test (R1.D[2] == 0) == singular
    end
end

@testset "More active constraints than variables" begin
    # Always singular, also if the last pivot is nonzero due to rounding errors
    n = 3
    Ath,bth = [Matrix(1.0I,2,2) Matrix(-1.0I,2,2)],ones(4)
    for seed in 1:20
        Random.seed!(seed)
        mpQP = ASCertain.MPQP(Matrix(1.0I,n,n),zeros(n,1),zeros(n,2),zeros(0,0),randn(n+1,n),ones(n+1,1),zeros(n+1,2))
        prob = ASCertain.setup_certproblem(mpQP)
        R = Region(collect(1:n),Ath,bth,prob;sing_tol=0.0)
        @test all(R.D .> 0)
        @test ASCertain.spawn_region(R,n+1,Ath,bth,Float64[],prob;sing_tol=0.0).D[end] == 0
        @test Region(collect(1:n+1),Ath,bth,prob;sing_tol=0.0).D[end] == 0
    end
end

@testset "Primal tolerance for each constraint" begin
    # DAQP (in C) scales primal_tol with the normalization of the constraints (large tolerance to make it visible)
    primal_tol = 1e-2
    n_diff, n_diff_unscaled = 0, 0
    for seed in 1:4
        Random.seed!(seed)
        n,m,nth = 4,10,2
        M = randn(n,n)
        H,f,f_theta,A,b,W = M*M'+0.1*I,randn(n),randn(n,nth),randn(m,n),rand(m),randn(m,nth)
        mpQP = ASCertain.MPQP(H,reshape(f,:,1),f_theta,zeros(0,0),A,reshape(b,:,1),W)
        P_theta = (A=zeros(nth,0),b=zeros(0),ub=ones(nth),lb=-ones(nth))
        primal_tols = primal_tol*[1/norm(r) for r in eachrow(A/cholesky(Symmetric(H)).U)]
        optss = (CertSettings(verbose=0,eps_primal=primal_tol,primal_tols=primal_tols), CertSettings(verbose=0,eps_primal=primal_tol))
        parts = [certify(mpQP,P_theta,Int[];opts=o)[1] for o in optss]
        for _ in 1:500
            θ = 2*rand(nth).-1
            d = DAQP.Model()
            DAQP.settings(d,Dict(:primal_tol=>primal_tol))
            DAQP.setup(d,copy(H),f+f_theta*θ,copy(A),b+W*θ,fill(-1e30,m),zeros(Cint,m))
            iter = DAQP.solve(d)[4].iterations
            iters = [[part[i].iter for i in ASCertain.pointlocation(θ,part)] for part in parts]
            n_diff += iters[1] != [iter]
            n_diff_unscaled += iters[2] != [iter]
        end
    end
    @test n_diff == 0
    @test n_diff_unscaled > 0
end

# Working sets of the C implementation of DAQP (from DAQP_jll) after 1,2,... iterations, obtained by limiting the number of
# iterations. The constraints are l(θ) ≤ Ax ≤ u(θ) with lower bounds as constraints m+1:2m (if there are any)
function daqp_c_path(H,f,A,u,l,AS0)
    m = length(u)
    sense = zeros(Cint,m)
    for i in AS0
        sense[mod1(i,m)] = i > m ? DAQP.ACTIVE+DAQP.LOWER : DAQP.ACTIVE
    end
    path = BitSet[]
    for k in 1:100
        d = DAQP.Model()
        DAQP.settings(d,Dict(:iter_limit=>k))
        DAQP.setup(d,copy(H),copy(f),copy(A),copy(u),copy(l),copy(sense))
        exitflag,info = DAQP.solve(d)[3:4]
        GC.@preserve d begin
            work = unsafe_load(Ptr{DAQP.Workspace}(d.work))
            WS = [unsafe_load(work.WS,i)+1 for i in 1:work.n_active]
            islower = [unsafe_load(work.sense,i)&DAQP.LOWER != 0 for i in WS]
        end
        push!(path,BitSet(WS+m*islower))
        exitflag == DAQP.ITERLIMIT || return path,exitflag,info.iterations
    end
    error("Too many iterations")
end

@testset "C implementation of DAQP" begin
    remove_repeated(path) = [path[i] for i in eachindex(path) if i == 1 || path[i] != path[i-1]]
    n,m,nth = 4,8,2
    for double_sided in (false,true), warm in (false,true), δ in (0,1e-5)
        n_compared, n_diff_iter, n_diff_path, n_infeasible = 0, 0, 0, 0
        for seed in 1:4
            Random.seed!(seed)
            M = randn(n,n)
            H,f,f_theta,A,b,W = M*M'+0.01*I,randn(n),randn(n,nth),randn(m,n),rand(m),randn(m,nth)
            if δ > 0 # Almost parallel constraints
                A[2,:], b[2], W[2,:] = A[1,:]+δ*randn(n), b[1]+δ*randn(), W[1,:]+δ*randn(nth)
            end
            mpQP = double_sided ?
                ASCertain.MPQP(H,reshape(f,:,1),f_theta,zeros(0,0),[A;-A],reshape([b;b.+1],:,1),[W;-W],[m+1:2m;1:m]) :
                ASCertain.MPQP(H,reshape(f,:,1),f_theta,zeros(0,0),A,reshape(b,:,1),W)
            P_theta = (A=zeros(nth,0),b=zeros(0),ub=ones(nth),lb=-ones(nth))
            AS0 = !warm ? Int[] : double_sided ? [1,m+4] : [1,4]
            part = certify(mpQP,P_theta,AS0;opts=daqp_c_settings(mpQP;verbose=0,store_ASs=true))[1]
            for _ in 1:100
                θ = 2*rand(nth).-1
                inds = ASCertain.pointlocation(θ,part)
                length(inds) == 1 || continue # (in a gap between regions, due to eps_gap)
                r = part[inds[1]]
                l = double_sided ? -(b.+1)+W*θ : fill(-1e30,m)
                path,exitflag,iter = daqp_c_path(H,f+f_theta*θ,A,b+W*θ,l,AS0)
                path = remove_repeated(path)
                path_cert = remove_repeated([BitSet(findall(c)) for c in eachcol(r.ASs)])
                if exitflag == DAQP.INFEASIBLE # The final (singular) working set is not stored in ASs
                    n_infeasible += 1
                    length(path) == length(path_cert)+1 && pop!(path)
                end
                n_compared += 1
                n_diff_iter += r.iter != iter
                n_diff_path += path != path_cert
            end
        end
        @test n_compared >= 390
        @test n_diff_iter == 0
        @test n_diff_path == 0
    end
end

@testset "Factorization in C" begin
    # Warm starts with almost parallel constraints, for which DAQP reorders the working set (daqp_pivot_last),
    # drops dependent constraints from the initial working set, and refactorizes the working set at the optimum
    n,m,nth = 6,14,2
    n_reordered = 0
    for (seed,δ) in ((1,1e-4),(2,1e-4),(3,1e-5),(4,1e-5),(5,1e-6),(3479,1e-4))
        Random.seed!(seed)
        M = randn(n,n)
        H,f,f_theta,A,b,W = M*M'+0.01*I,randn(n),randn(n,nth),randn(m,n),1 .+rand(m),randn(m,nth)
        for (i,j) in ((2,1),(4,3),(6,5))
            A[i,:], b[i], W[i,:] = A[j,:]+δ*randn(n), b[j]+δ*randn(), W[j,:]+δ*randn(nth)
        end
        mpQP = ASCertain.MPQP(H,reshape(f,:,1),f_theta,zeros(0,0),A,reshape(b,:,1),W)
        P_theta = (A=zeros(nth,0),b=zeros(0),ub=ones(nth),lb=-ones(nth))
        parts = [certify(mpQP,P_theta,[1,2,5];opts=daqp_c_settings(mpQP;verbose=0,storage_level=2,c_factorization))[1]
                 for c_factorization in (true,false)]
        n_diff_iter,n_diff_order,n_diff_D = 0,0,0
        θs = [2*rand(nth).-1 for _ in 1:200]
        seed == 3479 && push!(θs,[0.9036589305587945, 0.9950939610136489])
        for θ in θs
            inds = [ASCertain.pointlocation(θ,part) for part in parts]
            all(length.(inds) .== 1) || continue
            r,r_jl = parts[1][inds[1][1]],parts[2][inds[2][1]]
            d = DAQP.Model()
            DAQP.setup(d,copy(H),f+f_theta*θ,copy(A),b+W*θ,fill(-1e30,m),Cint[i in (1,2,5) for i in 1:m])
            exitflag,info = DAQP.solve(d)[3:4]
            GC.@preserve d begin
                work = unsafe_load(Ptr{DAQP.Workspace}(d.work))
                WS = [unsafe_load(work.WS,i)+1 for i in 1:work.n_active]
                D = [unsafe_load(work.D,i) for i in 1:work.n_active]
            end
            n_diff_iter += r.iter != info.iterations
            exitflag == DAQP.OPTIMAL || continue
            n_diff_order += r.AS != WS && sort(WS) != WS # (a refactorized working set is sorted)
            n_diff_D += r.AS == WS && !isapprox(r.D,D;atol=1e-8)
            n_reordered += r.AS != r_jl.AS
        end
        @test n_diff_iter == 0
        @test n_diff_order == 0
        @test n_diff_D == 0
    end
    @test n_reordered > 0
end

@testset "Simple bounds and equality constraints" begin
    nth = 2
    P_theta = (A=zeros(nth,0),b=zeros(0),ub=ones(nth),lb=-ones(nth))
    for seed in 1:24
        Random.seed!(seed)
        n,mg = rand(4:6),rand(4:7)
        ms,neq,δ = rand((0,2,n)),seed%3,rand((0,1e-5))
        m = ms+mg
        M = randn(n,n)
        H = isodd(seed) ? M*M'+0.01*I : Matrix(Diagonal(0.1 .+rand(n)))
        f,f_theta,A = randn(n),3*randn(n,nth),randn(mg,n)
        δ > 0 && (A[end,:] = A[end-1,:]+δ*randn(n)) # Almost parallel constraints
        bu,bl,W,senses = rand(m),-rand(m),[zeros(ms,nth);0.5*randn(mg,nth)],zeros(Cint,m)
        for i in ms+1:ms+neq
            bl[i] = bu[i] = 0.3*randn()
            iseven(i) && (senses[i] = DAQP.EQUALITY) # (also detected from the bounds)
        end
        ms > 0 && seed%5 == 0 && (bl[1] = bu[1] = 0.2)
        bl[m-2] = -Inf # One-sided
        AS0 = isodd(seed÷2) ? [2m,m-1] : Int[] # Lower bound of m and upper bound of m-1
        mpQP = (;H,f,f_theta,A,bu,bl,W,senses)

        part = certify(mpQP,P_theta,AS0;opts=daqp_c_settings(mpQP;verbose=0,storage_level=2))[1]
        part_jl = certify(mpQP,P_theta,AS0;opts=CertSettings(verbose=0))[1]
        eqs = findall(bu .== bl)
        # daqp_jl does not support ignored constraints
        q = ASCertain.singlesided(mpQP)
        rows = findall(q.senses .!= DAQP.IMMUTABLE)
        q = ASCertain.MPQP(q.H,q.f,q.f_theta,q.H_theta,q.A[rows,:],q.b[rows,:],q.W[rows,:],Int[],q.senses[rows])
        AS0_jl = Int[findfirst(==(i),rows) for i in [eqs;AS0]]
        n_diff,n_diff_WS,n_diff_D,n_diff_jl,n_tested = 0,0,0,0,0
        for _ in 1:50
            θ = 2*rand(nth).-1
            inds = ASCertain.pointlocation(θ,part)
            if(length(inds) == 1)
                n_tested += 1
                r = part[inds[1]]
                sense = copy(senses)
                isempty(AS0) || (sense[m] = DAQP.ACTIVE+DAQP.LOWER; sense[m-1] = DAQP.ACTIVE)
                d = DAQP.Model()
                DAQP.setup(d,copy(H),f+f_theta*θ,copy(A),bu+W*θ,max.(bl,-1e30)+W*θ,sense)
                exitflag,info = DAQP.solve(d)[3:4]
                n_diff += r.iter != info.iterations || (exitflag == DAQP.INFEASIBLE) != (r.state == ASCertain.INFEASIBLE)
                if(exitflag == DAQP.OPTIMAL && r.state == ASCertain.OPTIMAL)
                    GC.@preserve d begin
                        work = unsafe_load(Ptr{DAQP.Workspace}(d.work))
                        WS = [unsafe_load(work.WS,i)+1 for i in 1:work.n_active]
                        D = [unsafe_load(work.D,i) for i in 1:work.n_active]
                    end
                    n_diff_WS += mod1.(r.AS,m) != WS
                    n_diff_D += r.D != D # (exactly the same factorization)
                    @test eqs ⊆ r.AS
                end
            end
            inds = ASCertain.pointlocation(θ,part_jl)
            if(δ == 0 && length(inds) == 1)
                n_diff_jl += part_jl[inds[1]].iter != DAQP.daqp_jl(QP(q,θ),copy(AS0_jl))[5]
            end
        end
        @test n_tested >= 48
        @test n_diff == 0
        @test n_diff_WS == 0
        @test n_diff_D == 0
        @test n_diff_jl == 0
    end

    # Linearly dependent equality constraints
    A = [1.0 1 0; 0 1 1; 1 2 1]
    mpQP(b3,W3) = (H=Matrix(1.0I,3,3),f=zeros(3),f_theta=[1.0 0;0 1;1 1],A,bu=[0.1,0.2,b3,1,1],bl=[0.1,0.2,b3,-1,-1],
                   W=[1.0 0;0 1;W3;0 0;0 0],senses=zeros(Cint,5))
    q = mpQP(0.3,[1.0 1]) # Implied by the first two
    q = merge(q,(A=[A;[1.0 0 0;0 0 1]],))
    for opts_eq in (daqp_c_settings(q;verbose=0),CertSettings(verbose=0))
        part = certify(q,P_theta;opts=opts_eq)[1]
        @test all(r->issubset([1,2],r.AS) && 3 ∉ r.AS && 8 ∉ r.AS,part)
        for (b3,W3) in ((0.4,[1.0 1]),(0.3,[1.0 0])) # Not implied
            @test_throws ErrorException certify(merge(mpQP(b3,W3),(A=q.A,)),P_theta;opts=opts_eq)
        end
    end
    @test_throws ErrorException certify(merge(q,(H=zeros(3,3),)),P_theta;opts=CertSettings(verbose=0)) # LP
end

@testset "Cycling and refactorization" begin
    # Almost parallel constraints, for which rounding errors would make the certification cycle, or for which constraints
    # are dropped when DAQP refactorizes the working set
    δ,n_compared,n_diff = 1e-5,0,0
    P_theta = (A=zeros(2,0),b=zeros(0),ub=ones(2),lb=-ones(2))
    for seed in (14,39,42,59,73,96,102)
        Random.seed!(seed)
        n,m = rand(3:7),rand(4:10)
        M = randn(n,n)
        H,f,f_theta,A = M*M'+0.01*I,randn(n,1),3*randn(n,2),randn(m,n)
        A[end,:] = A[end-1,:]+δ*randn(n)
        A[1,:] = A[2,:]+δ*randn(n)
        bu,bl,W = rand(m),-rand(m),0.5*randn(m,2)
        mpQP = ASCertain.MPQP(H,f,f_theta,zeros(0,0),[A;-A],reshape([bu;-bl],:,1),[W;-W],[m+1:2m;1:m])
        part = certify(mpQP,P_theta;opts=daqp_c_settings(mpQP;verbose=0))[1]
        @test all(r->r.state != ASCertain.ITERLIM,part)
        for _ in 1:100
            θ = 2*rand(2).-1
            inds = ASCertain.pointlocation(θ,part)
            length(inds) == 1 || continue
            d = DAQP.Model()
            DAQP.setup(d,copy(H),f[:]+f_theta*θ,copy(A),bu+W*θ,bl+W*θ,zeros(Cint,m))
            n_compared += 1
            n_diff += part[inds[1]].iter != DAQP.solve(d)[4].iterations
        end
    end
    @test n_compared >= 690
    @test n_diff == 0
end

@testset "Witnesses" begin
    # Avoiding LPs with witness points/box bounds should not change the partition
    mpQP_w,P_theta_w = ASCertain.generate_mpQP(5,8,2)
    sigs, lp_counts = [], Int64[]
    for use_witnesses in (false,true)
        opts_w = CertSettings(verbose=0,use_witnesses=use_witnesses)
        prob_w,P_w,_ = ASCertain.normalize(ASCertain.setup_certproblem(mpQP_w),deepcopy(P_theta_w),deepcopy(mpQP_w))
        ws = ASCertain.setup_workspace(P_w,opts_w.max_constraints)
        A = [Matrix{Float64}(I,2,2) Matrix{Float64}(-I,2,2) P_w.A]
        b = [P_w.ub;-P_w.lb;P_w.b]
        part = ASCertain.certify(Region(Int64[],A,b,prob_w),prob_w,ws,opts_w)[1]
        DAQP.free_c_workspace(ws.DAQP_workspace)
        push!(sigs,partition_signature(part))
        push!(lp_counts,ws.lp_count)
    end
    @test sigs[1] == sigs[2]
    @test lp_counts[2] < lp_counts[1]
end

@testset "Region boxes" begin
    # Bounding the regions by boxes (with and without tightening) should not change the partition
    mpQP_b,P_theta_b = ASCertain.generate_mpQP(6,12,3)
    prob_b,P_b,_ = ASCertain.normalize(ASCertain.setup_certproblem(mpQP_b),deepcopy(P_theta_b),deepcopy(mpQP_b))
    sigs, lp_counts = [], Int64[]
    for (use_region_box,threshold) in ((false,0),(true,0),(true,2))
        opts_b = CertSettings(verbose=0,use_region_box=use_region_box,
                              box_tightening_threshold=threshold)
        ws = ASCertain.setup_workspace(P_b,opts_b.max_constraints)
        part = ASCertain.certify(prob_b,P_b,Int64[],opts_b;ws)[1]
        DAQP.free_c_workspace(ws.DAQP_workspace)
        push!(sigs,partition_signature(part))
        push!(lp_counts,ws.lp_count)
    end
    @test sigs[1] == sigs[2] == sigs[3]
    @test lp_counts[2] <= lp_counts[1]
end

@testset "LPcert" begin
    n,m,nth = 5,20,4;
    mpLP,P_theta = ASCertain.generate_mpQP(n,m,nth;double_sided=false)
    mpLP.H[:,:] .= 0 # Make LP
    part,max_iter = certify(mpLP,P_theta;opts,normalize=false);

    N=1000;
    ths = 2*rand(nth,N).-1;
    containment_inds = Int64[];
    diff_iters = zeros(Int64,N);
    for n = 1:N
        th = ths[:,n]
        inds = ASCertain.pointlocation(th,part,eps_gap=opts.eps_gap);
        push!(containment_inds,length(inds))
        if(length(inds)>0)
            x,lam,exitflag,AS,iter = ASCertain.dsimplex(mpLP.f[:],mpLP.A,mpLP.b+mpLP.W*th,Int64[]);
            diff_iters[n] = part[inds[1]].iter-iter;
            if(diff_iters[n] != 0)
                println(diff_iters[n])
                readline()
            end
        end
    end
    @test ~any(containment_inds.==0) # No holes
    @test ~any(containment_inds.>1) # No overlap
    @test sum(abs.(diff_iters))==0 # Agreement with MC simulations

    # Unbounded
    n,m,nth = 5,1,4; # m < n => unboudned LP
    f = randn(n);
    A = randn(m,n);
    b =  rand(nth+1,m);
    bounds_table=collect(1:m);
    senses = zeros(Cint,m);

    prob = ASCertain.DualLPCertProblem(f,A,b,nth,n,bounds_table,senses)
    P_theta = (A = zeros(nth,0), b=zeros(0), ub=ones(nth),lb=-ones(nth))
    part,max_iter = certify(prob,P_theta,Int64[],opts);
    @test length(part)==1 && part[1].state == ASCertain.UNBOUNDED
end

@testset "LP merged" begin
    n,m,nth = 5,20,4;
    f = randn(n);
    A = randn(m,n);
    b =  rand(nth+1,m);
    bounds_table=collect(1:m);
    senses = zeros(Cint,m);

    prob = ASCertain.DualLPCertProblem(f,A,b,nth,n,bounds_table,senses)
    P_theta = (A = zeros(nth,0), b=zeros(0), ub=ones(nth),lb=-ones(nth))
    exp_sol = merged_certify(prob,P_theta,Int64[],opts);
end

@testset "Callbacks" begin
    # Test pop callback by always returning true (leading to skipping an iteration)
    test_pop_callback=(r,p,w,o) -> true
    cb_opts =  CertSettings()
    cb_opts.verbose=0
    cb_opts.storage_level=2
    push!(cb_opts.pop_callbacks,test_pop_callback)
    (part,iter_max,N_fin,ASs,bin) = certify(mpQP,P_theta;opts=cb_opts);
    @test length(part) == 0

    # Reset pop_callbacks
    cb_opts.pop_callbacks = Function[]
    # Test termination callback by settings regions state to ADD for all terminated regions
    test_termination_callback=(reg,ws) -> (reg.state=ASCertain.ADD)
    push!(cb_opts.termination_callbacks,test_termination_callback)
    (part,iter_max,N_fin,ASs,bin) = certify(mpQP,P_theta;opts=cb_opts);
    @test length(part) > 0
    @test all([p.state == ASCertain.ADD for p in part])
end

@testset "Default Overflow" begin
    (part,iter_max,N_fin,ASs, bin) = certify(mpQP,P_theta;opts);
    of_opts = CertSettings();
    of_opts.verbose=2
    of_opts.storage_level=2
    of_opts.output_limit = ceil(N_fin/2)
    (part_of,iter_max_of,N_fin_of,ASs_of,bin_of) = certify(mpQP,P_theta;opts=of_opts);
    @test(iter_max_of == iter_max)
    @test(N_fin_of < N_fin)
end

@testset "Try simple callback" begin
    opts = CertSettings();
    condition = (S,prob,ws,opts) -> (length(S) > 10)
    function test_callback(S,prob,ws,opts)
        println("Inside test_callback | stack length: $(length(S)) | final stack length: $(length(ws.F))")
        return true  # true  means that certify will terminate
    end
    push!(opts.conditioned_callbacks, (condition, test_callback))
    certify(mpQP,P_theta;opts);
end

@testset "Step Overflow" begin
    # Several (seeded) problems, since a discrepancy might only show for some of them
    for seed in 1:10
        Random.seed!(seed)
        n,m,nth = 5,5,4
        mpQP,P_theta = ASCertain.generate_mpQP(n,m,nth)
        opts_baseline = CertSettings()
        opts.storage_level = 2;
        (part,iter_max,N_fin,ASs, bin) = certify(mpQP,P_theta;opts=opts_baseline); # Baseline

        function my_overflow_handle(S::Vector{Region}, prob, ws, opts)
            # Implicit representation -> Explicit representation
            for region in S
                region.Ath= [ws.Ath[:,1:region.start_ind] region.Ath];
                region.bth= [ws.bth[1:region.start_ind]; region.bth];
                region.start_ind = 0;
            end
            return [S;ws.F],NaN,NaN
        end

        of_opts = CertSettings();
        of_opts.verbose=0
        of_opts.storage_level=2
        of_opts.output_limit = 1
        of_opts.overflow_handle = my_overflow_handle


        prob = ASCertain.setup_certproblem(mpQP;normalize=true);
        prob,P_theta,mpQP = ASCertain.normalize(prob,deepcopy(P_theta),deepcopy(mpQP));
        ws = ASCertain.setup_workspace(P_theta,1000);

        A = [Matrix{Float64}(I,nth,nth) Matrix{Float64}(-I,nth,nth) P_theta.A];
        b = [P_theta.ub;-P_theta.lb;P_theta.b];
        R0 = Region(Int64[],A,b,prob);
        S = [R0]

        part_of_final = Region[]
        while !isempty(S)
            ASCertain.reset_workspace(ws)
            part_of,_ = certify(S,prob,ws,of_opts);
            S = Region[]
            while !isempty(part_of)
                p = pop!(part_of)
                if(is_finished(p))
                    push!(part_of_final,p)
                else
                    push!(S,p)
                end
            end
        end
        @test(partition_signature(part_of_final) == partition_signature(part))
    end
end

@testset "Compoute explicit solution LP" begin
    n,m,nth = 5,5,4
    mpQP,P_theta = ASCertain.generate_mpQP(n,m,nth)
    dprob = ASCertain.setup_certproblem(mpQP)
    opts = CertSettings();
    opts.storage_level=2
    opts.verbose=0
    AS0 = Int64[];
    (part,iter_max,N_fin,ASs, bin) = certify(mpQP,P_theta,AS0;opts);
    ASCertain.explicit_solution(part[1],dprob)

    n,m,nth = 5,20,4;
    mpLP,P_theta = ASCertain.generate_mpQP(n,m,nth;double_sided=false);
    mpLP.H[:,:] .= 0 # Make LP
    part,max_iter = certify(mpLP,P_theta;opts,normalize=false);
    dprob = ASCertain.setup_certproblem(mpLP);
    ASCertain.explicit_solution(part[1],dprob)
end

@testset "Compute explicit solution" begin
    n,m,nth = 5,5,4
    mpQP,P_theta = ASCertain.generate_mpQP(n,m,nth)
    dprob = ASCertain.setup_certproblem(mpQP)
    opts = CertSettings();
    opts.storage_level=2
    opts.verbose=0
    AS0 = Int64[];
    (part,iter_max,N_fin,ASs, bin) = certify(mpQP,P_theta,AS0;opts);
    ASCertain.explicit_solution(part[1],dprob)

    n,m,nth = 5,20,4;
    mpLP,P_theta = ASCertain.generate_mpQP(n,m,nth;double_sided=false);
    mpLP.H[:,:] .= 0 # Make LP
    part,max_iter = certify(mpLP,P_theta;opts,normalize=false);
    dprob = ASCertain.setup_certproblem(mpLP);
    ASCertain.explicit_solution(part[1],dprob)
end

@testset "Distributed certify" begin
    new_workers = addprocs(2; exeflags="--project=$(Base.active_project())")
    try
        dist_opts = CertSettings()
        dist_opts.verbose = 0
        dist_opts.storage_level = 2
        dist_opts.compute_chebyball = true
        dist_opts.store_ASs = true

        Random.seed!(8) # (a small problem)
        mpQP,P_theta = ASCertain.generate_mpQP(5,5,4)
        seq_part, seq_iter_max, seq_N_fin, seq_ASs, seq_bin = certify(mpQP,P_theta,Int64[];opts=dist_opts)
        dist_part, dist_iter_max, dist_N_fin, dist_ASs, dist_bin = certify(mpQP,P_theta,Int64[];opts=dist_opts,workers=new_workers)

        @test dist_iter_max == seq_iter_max
        @test dist_N_fin == seq_N_fin
        @test length(dist_part) == length(seq_part)
        @test size(dist_ASs) == size(seq_ASs)

        for region in dist_part
            θ, _ = region.chebyball
            inds = ASCertain.pointlocation(θ,seq_part,eps_gap=dist_opts.eps_gap)
            @test length(inds) == 1
            seq_region = seq_part[inds[1]]
            @test seq_region.state == region.state
            @test seq_region.iter == region.iter
            @test seq_region.AS == region.AS
        end

        for region in seq_part
            θ, _ = region.chebyball
            inds = ASCertain.pointlocation(θ,dist_part,eps_gap=dist_opts.eps_gap)
            @test length(inds) == 1
            dist_region = dist_part[inds[1]]
            @test dist_region.state == region.state
            @test dist_region.iter == region.iter
            @test dist_region.AS == region.AS
        end
    finally
        rmprocs(new_workers)
    end
end
