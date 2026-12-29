## Parametric AS iteration 
function parametric_AS_iteration(prob::DualCertProblem,region::Region,opts::CertSettings,ws::CertWorkspace,S::Vector{Region})
    for callback in opts.pop_callbacks
        # if callback returns true => skip iteration
        (callback(region,prob,ws,opts)) && return
    end
    # Check if iteration limit is reached
    if(region.iter >= opts.iter_limit)
        region.state=ITERLIM
        terminate(region,ws,opts,opts.storage_level) 
        return
    end

    # Perform usual iteration
    if(region.state==ADD)
        cert_add_constraint(prob,region,opts,ws,S);
    else
        cert_remove_constraint(prob,region,opts,ws,S);
    end
end

## Add constraint
function cert_add_constraint(prob::CertProblem,region::Region,opts::CertSettings,ws::CertWorkspace,partition::Vector{Region})
    npart0 = length(partition)
    # No indices can be added -> Global optimum
    cands = region.IS[:];
    cands[prob.bounds_table[region.AS]].=false;# Both bounds cannot be active 
    for i in eachindex(cands) # Equality constraints (and ignored constraints) are never added
        prob.senses[i]&DAQP.IMMUTABLE != 0 && (cands[i] = false)
    end
    cands[region.feas_cons].=false;# These constraints cannot be primal infeasible 
    ind_cands = findall(cands); 
    is_cycling(region,opts) && empty!(ind_cands)
    #ind_cands = setdiff(ind_cands,region.feas_cons);

    if(isempty(ind_cands))
        if(opts.prune_subsequences && region.n_siblings > 0)
            return nothing
        end
        region.state=OPTIMAL;
        terminate_optimal(prob,region,opts,ws,partition);
        return nothing 
    end

    # Update feasibility model 
    update_feas_model(region,ws)
    reset_witnesses!(ws,region)

    # Compute μ
    μ = compute_slack(region,prob,ind_cands)
    # Set primal tolerance
    ϵp = isempty(opts.primal_tols) ? opts.eps_primal : opts.primal_tols[ind_cands];

    # Tighten the box of the region (inherited by its subtree) if many candidates cannot be decided by it
    if(opts.use_witnesses && opts.box_tightening_threshold > 0 && !isempty(region.box) &&
       count_box_undecided(μ,ws,ϵp.-opts.delta_mu,opts.eps_gap) >= opts.box_tightening_threshold)
        projection_box!(region,ws)
    end

    # Update flop count
    haskey(region.kappa,:flops) && flops_compute_slack(region,prob.n)

    # Execute callbacks
    for callback in opts.add_callbacks
        callback(region,ws,opts,μ);
    end
    # Only i s.t. μᵢ(θ) < -ϵ can be added
    negative_cands = collect(1:length(ind_cands));
    pos_cands = Int64[]; 
    prune_candidates(μ,ws,ϵp.-opts.delta_mu,opts.eps_gap,negative_cands,pos_cands;use_witnesses=opts.use_witnesses);
    region.feas_cons[ind_cands[pos_cands]].=1;

    # Θʲ=∅ ∀j ⟹ Θ* = Θ  
    if(isempty(negative_cands))
        if(opts.prune_subsequences && region.n_siblings > 0)
            return nothing
        end
        region.state=OPTIMAL;
        region.Ath= zeros(prob.n_theta,0); 
        region.bth= zeros(0); 
        terminate_optimal(prob,region,opts,ws,partition);
        return nothing;
    end

    # Compute added regions
    for i in negative_cands
        added_regions!(partition,region,prob,opts,ws,μ,ϵp,ind_cands,negative_cands,i,1,0)
    end

    if(opts.prune_subsequences && length(partition) > npart0)   
        return nothing
    end
    # Check if there are any parmameters in Θ which leads to μ(θ) ≥ - ϵ
    k=0;
    for neg_ind in negative_cands #for j ∈ AS  : j≂̸i
        ws.Ath[:,ws.m+k+1] = -μ[1:end-1,neg_ind];
        ws.bth[ws.m+k+1] = μ[end,neg_ind]+ tol_at(ϵp,neg_ind)
        ws.bth[ws.m+k+1] += opts.delta_mu; # Take into account round-off errors

        #Normalize
        k=normalize_halfplane!(ws.Ath,ws.bth,ws.m+k+1;rhs_offset=opts.eps_gap)-ws.m
        (k<=-1)&& return nothing; # Trivially infeasible
    end
    if(find_feasible_point(ws,k,opts.use_witnesses) > 0)
        ws.m+=k #Update global model (since last)  
        region.state=OPTIMAL;
        region.start_ind =ws.m;
        terminate_optimal(prob,region,opts,ws,partition);
    end

    return nothing 
end

## In exact arithmetic, the dual objective increases => a working set never recurs for a CSP that is dual feasible. If it does, the
# constraints are only violated due to rounding errors (for small pivots). DAQP in C also stops if it is cycling
is_cycling(region,opts) = opts.c_factorization && !isempty(region.D) && minimum(region.D) < 1e-6 &&
    count(c->(sum(c) == length(region.AS) && all(i->c[i],region.AS)),eachcol(region.ASs)) >= 3

## Terminate a region where the working set is optimal
function terminate_optimal(prob,region,opts,ws,partition)
    # DAQP in C refactorizes the working set (once) if a pivot is small, with the constraints in order. This takes an
    # iteration, and if the working set then becomes singular, some constraints are dropped and the iterations continue
    if(opts.refactor_tol > 0 && length(region.D) > 2 && minimum(region.D) < opts.refactor_tol && !haskey(region.kappa,:refactored))
        region.iter += 1
        WS,L,D = activate_constraints(region.AS,prob,opts)
        n_active, order = length(region.AS), indexin(WS,region.AS)
        region.IS[setdiff(region.AS,WS)] .= true
        region.AS,region.L,region.D,region.Lam = WS,L,D,region.Lam[:,order]
        if(length(WS) < n_active)
            region.Lam = [zeros(prob.n_theta,length(WS)); ones(1,length(WS))]
            region.feas_cons = falses(length(region.feas_cons))
            region.add_ind, region.reuse_ind = 0, 0
            region.kappa = merge(region.kappa,Dict{Symbol,Any}(:refactored=>true))
            region.state = REMOVE
            push!(partition,region)
            return
        end
    end
    region.ASs=[region.ASs falses(size(region.ASs,1))];
    region.ASs[region.AS,end].=true;
    terminate(region,ws,opts,opts.storage_level);
end

## Add regions where candidate i is added, i.e., where μᵢ(θ) < -ϵᵢ and μᵢ(θ) < μⱼ(θ) for all j with μⱼ(θ) < -ϵⱼ
# The conditions for cands[1:pos-1] are ws.Ath[:,ws.m+1:ws.m+k]. If ϵⱼ > ϵᵢ, the most violated constraint j might be within its
# tolerance => also the region where μⱼ(θ) ≤ μᵢ(θ) and μⱼ(θ) ≥ -ϵⱼ
function added_regions!(partition,region,prob,opts,ws,μ,ϵp,ind_cands,cands,i,pos,k)
    m = ws.m
    halfplane!(k,a,b) = (ws.Ath[:,m+k+1] .= a; ws.bth[m+k+1] = b;
                         max(normalize_halfplane!(ws.Ath,ws.bth,m+k+1;rhs_offset=opts.eps_gap)-m,-1))
    μi = @view μ[1:end-1,i]
    # DAQP in C compares both bounds of a constraint before it continues with the next one
    order(j) = opts.c_factorization ? min(ind_cands[j],prob.bounds_table[ind_cands[j]]) : ind_cands[j]
    while pos <= length(cands)
        j = cands[pos]; pos += 1
        if(i==j)
            # μᵢ(θ) < -ϵ (delta_mu takes into account round-off errors)
            k = halfplane!(k,μi,-μ[end,i]-tol_at(ϵp,i)+opts.delta_mu)
        else
            μj = @view μ[1:end-1,j]
            Δϵ = tol_at(ϵp,j)-tol_at(ϵp,i)
            if(Δϵ > opts.eps_gap*max(norm(μi),norm(μj))) # (otherwise empty)
                # μⱼ(θ) ≤ μᵢ(θ), μⱼ(θ) ≥ -ϵⱼ
                tie = istie(μi-μj, μ[end,j]-μ[end,i], max(norm(view(μ,:,i)),norm(view(μ,:,j))))
                kj = tie ? (order(j) < order(i) ? k : -1) : halfplane!(k,μj-μi,μ[end,i]-μ[end,j]+2*opts.delta_mu)
                kj >= 0 && (kj = halfplane!(kj,-μj,μ[end,j]+tol_at(ϵp,j)+opts.delta_mu))
                if(kj >= 0 && find_feasible_point(ws,kj,opts.use_witnesses) > 0)
                    added_regions!(partition,region,prob,opts,ws,μ,ϵp,ind_cands,cands,i,pos,kj)
                end
            end
            # μᵢ(θ) < μⱼ(θ)
            if(istie(μi-μj, μ[end,j]-μ[end,i], max(norm(view(μ,:,i)),norm(view(μ,:,j)))))
                order(j) < order(i) ? (return nothing) : continue
            end
            k = halfplane!(k,μi-μj,-μ[end,i]+μ[end,j]+2*opts.delta_mu)
        end
        k == -1 && return nothing # Trivially infeasible
    end
    # Check if Θᵢ ≂̸ ∅
    if((j_wit = find_feasible_point(ws,k,opts.use_witnesses)) > 0)
        new_region=spawn_region(region,ind_cands[i],ws.Ath[:,m+1:m+k],ws.bth[m+1:m+k],Float64[],prob;opts.sing_tol,cfact=c_factorization(ws,prob,opts));
        new_region.witness = witness_point(ws,j_wit,opts.use_witnesses)
        push!(partition,new_region);
    end
    return nothing
end

# p = -G⁻¹eᵢ/(G⁻¹eᵢ)ᵢ for G = LDL'
function dependency_direction(L,D,i)
    U = UnitLowerTriangular(L)
    p = U'\((U\Float64.(1:length(D) .== i))./D)
    return p./(-p[i])
end

## Remove constraint
function cert_remove_constraint(prob::DualCertProblem,region::Region,opts::CertSettings,ws::CertWorkspace,partition::Vector{Region})
    npart0 = length(partition)
    # Empty AS => Trivial CSP 
    if(isempty(region.AS)) 
        region.state=ADD;
        region.Lam= zeros(prob.n_theta+1,0);
        region.n_siblings=0;
        push!(partition,region);
        return nothing 
    end

    # Append constraints 
    update_feas_model(region,ws)
    reset_witnesses!(ws,region)

    n_active = length(region.AS);

    # TODO Singulariy only needs to be checked directly after addition...
    # TODO Pivoting...
    # Check singularity
    # Same tolerance as for zero pivots in updateLDLadd (DAQP in C only checks the last pivot)
    singular_ind = opts.c_factorization ? (region.D[end] < opts.sing_tol ? n_active : nothing) : findfirst(<(opts.sing_tol),region.D)
    singular = !isnothing(singular_ind);

    # Compute λᶜ (Constrained stationary point)
    if(!singular)
        λᶜ = .- view(prob.d, :, region.AS)
        ldiv!(UnitLowerTriangular(region.L),adjoint(λᶜ));
        λᶜ./=region.D';
        rdiv!(λᶜ,UnitLowerTriangular(region.L));
        #Update flops count
        haskey(region.kappa,:flops) && flops_solve_kkt(region)
    else
        #Update flops count
        haskey(region.kappa,:flops) && flops_singular_direction(region)
    end

    # Execute callbacks
    for callback in opts.rm_callbacks
        callback(region,ws,opts,λᶜ);
    end

    # === Partition Θ depending on constraints that are removed  === 
    if(region.add_ind == 0) # No constraint has been added to AS yet  (Case b2)
        # TODO  can we use region.feas_cons?
        #feas_inds=collect(1:n_active);
        feas_inds = Int64[]; # Only inequality constraints can be removed
        for (k,ind) in enumerate(region.AS)
            if(prob.senses[ind]&DAQP.IMMUTABLE==0)
                push!(feas_inds,k);
            end
        end
        # Only keep i such that λ*ᵢ(θ) < -ϵ for some θ∈Θ 
        prune_candidates(λᶜ[:,feas_inds],ws,opts.eps_dual,opts.eps_gap,feas_inds,Int64[];use_witnesses=opts.use_witnesses);
        # Candidates... 
        Δλ = -λᶜ+region.Lam;
        Ath_tmp = @view ws.Ath[:,(ws.m+1):(ws.m+length(feas_inds))];
        bth_tmp = @view ws.bth[(ws.m+1):(ws.m+length(feas_inds))];

        for (k_outer,i) in enumerate(feas_inds)
            k=0
            for j in filter(x->x!=i,feas_inds) #for j ∈ AS  : j≂̸i
                # α_i(θ) < α_j(θ)
                # TODO ===== Make sure that H*_k H cancels in the dual case.. =======  
                Ath_tmp[:,k+1] .= -region.Lam[end,j].*Δλ[1:end-1,i].+region.Lam[end,i].*Δλ[1:end-1,j];
                bth_tmp[k+1] = region.Lam[end,j]*Δλ[end,i]-region.Lam[end,i]*Δλ[end,j];
                if istie(view(Ath_tmp,:,k+1), bth_tmp[k+1],
                         max(abs(region.Lam[end,j])*norm(view(Δλ,:,i)), abs(region.Lam[end,i])*norm(view(Δλ,:,j))))
                    j < i ? (k=-1; break) : continue
                end
                # Normalize
                k=normalize_halfplane!(Ath_tmp,bth_tmp,k+1;rhs_offset=opts.eps_gap)
                (k==-1)&& break; # trivially infeasible
            end
            (k==-1) && continue # trivially infeasible 

            # λ*ᵢ(θ) < -ϵ
            Ath_tmp[:,k+1] .= λᶜ[1:end-1,i];
            bth_tmp[k+1] = -λᶜ[end,i]-opts.eps_dual;
            # Normalize
            norm_factor = norm(Ath_tmp[:,k+1],2);
            k=normalize_halfplane!(Ath_tmp,bth_tmp,k+1;rhs_offset=opts.eps_gap)
            (k==-1)&& continue; # trivially infeasible

            # Check if Θᵢ≂̸ ∅
            if((j_wit = find_feasible_point(ws,k,opts.use_witnesses)) > 0)
                # Direction G⁻¹eᵢ => Lam is projected onto the reduced working set (preserves the order of the ratios α)
                L = UnitLowerTriangular(region.L)
                p̂ = L'\((L\Float64.(1:n_active .== i))./region.D)
                new_region = spawn_region(region,-i,Ath_tmp[:,1:k],bth_tmp[1:k],p̂,prob;opts.sing_tol,cfact=c_factorization(ws,prob,opts));
                new_region.witness = witness_point(ws,j_wit,opts.use_witnesses)
                push!(partition,new_region);
            end
        end

    elseif(region.add_ind > 0) # A constraint had been added to AS (Case b1) 
        # Compute λ* and/or p̂ 
        if(!singular)
            # -G⁻¹eᵢ, where i is the added constraint (which is last, unless the working set has been reordered)
            i_add = something(findfirst(==(region.add_ind),region.AS),n_active)
            p̂= i_add == n_active ? -DAQP.compute_singulardirection(region.L,region.D,n_active) :
                dependency_direction(region.L,region.D,i_add)
        else
            p̂= -DAQP.compute_singulardirection(region.L,region.D,singular_ind)
            !isnothing(prob.c_ldp) && prob.c_ldp.reversed[region.AS[singular_ind]] && (p̂ .*= -1)
        end

        # Update feasible candidates
        for i in findall(region.feas_cons)
            region.feas_cons[i] = dot(view(prob.MM,i,region.AS),p̂) < 0
        end
        feas_inds = Int64[]
        for i in 1:n_active # (p̂ < 0 for the added constraint)
            if((prob.senses[region.AS[i]]&DAQP.IMMUTABLE == 0) && p̂[i]>opts.eps_zero)
                push!(feas_inds,i);
            end
        end

        if(singular)
            if(isempty(feas_inds)) # Primal infeasible problem 
                region.state=INFEASIBLE;
                region.Ath= zeros(prob.n_theta,0); 
                region.bth= zeros(0); 
                terminate(region,ws,opts,opts.storage_level);
                opts.verbose >= 2 && println("Infeasible region found")
                return nothing 
            else
                Ath_tmp = @view ws.Ath[:,(ws.m+1):(ws.m+length(feas_inds)-1)];
                bth_tmp = @view ws.bth[(ws.m+1):(ws.m+length(feas_inds)-1)];
            end
        else # Nonsingular reduced Hessian
            # Only keep i such that λ*ᵢ(θ) < -ϵ for some θ∈Θ 
            # TODO: eps_gap becomes normalized here...
            prune_candidates(λᶜ[:,feas_inds],ws,opts.eps_dual,opts.eps_gap,feas_inds,Int64[];use_witnesses=opts.use_witnesses);
            Ath_tmp = @view ws.Ath[:,(ws.m+1):(ws.m+length(feas_inds))];
            bth_tmp = @view ws.bth[(ws.m+1):(ws.m+length(feas_inds))];
            if(isempty(feas_inds))
                # Θʲ=∅ ∀j ⟹ Θ^CSP = Θ  
                region.Lam = λᶜ;
                region.Ath= zeros(prob.n_theta,0); 
                region.bth= zeros(0); 
                region.state=ADD;
                region.start_ind = ws.m;
                region.n_siblings=0;
                push!(partition,region);
                return nothing 
            end
        end

        # Partition Θ based on removals from AS
        for i in feas_inds
            k=0
            for j in (filter(x->x!=i,feas_inds)) #for j ∈ AS  : j≂̸i
                # α_i(θ) < α_j(θ)
                Ath_tmp[:,k+1] .= -p̂[i].*region.Lam[1:end-1,j].+p̂[j].*region.Lam[1:end-1,i];
                bth_tmp[k+1] = p̂[i]*region.Lam[end,j]-p̂[j]*region.Lam[end,i];
                if istie(view(Ath_tmp,:,k+1), bth_tmp[k+1],
                         max(abs(p̂[i])*norm(view(region.Lam,:,j)), abs(p̂[j])*norm(view(region.Lam,:,i))))
                    j < i ? (k=-1; break) : continue
                end
                # Normalize
                k=normalize_halfplane!(Ath_tmp,bth_tmp,k+1;rhs_offset=opts.eps_gap)
                (k==-1)&& break; # trivially infeasible
            end
            (k==-1) && continue #trivially infeasible

            if(!singular)
                # λ*ᵢ(θ) < -ϵ
                Ath_tmp[:,k+1] .= λᶜ[1:end-1,i];
                bth_tmp[k+1] = -λᶜ[end,i]-opts.eps_dual;
                # Normalize
                k=normalize_halfplane!(Ath_tmp,bth_tmp,k+1;rhs_offset=opts.eps_gap)
                (k==-1)&& continue; # trivially infeasible
            end

            # Check if Θᵢ≂̸ ∅
            if((j_wit = find_feasible_point(ws,k,opts.use_witnesses)) > 0)
                new_region = spawn_region(region,-i,Ath_tmp[:,1:k],bth_tmp[1:k],p̂,prob;opts.sing_tol,cfact=c_factorization(ws,prob,opts));
                new_region.witness = witness_point(ws,j_wit,opts.use_witnesses)
                push!(partition,new_region);
            end
        end
    end
    # Create Θ_CSP, i.e., θ∈Θ s.t. λ*(θ)≥-ϵ
    if(singular)  
        return nothing# CSP not defined for singular case
    end
    k=0
    for feas_ind in feas_inds #for j ∈ AS  : j≂̸i
        ws.Ath[:,ws.m+k+1] = -λᶜ[1:end-1,feas_ind];
        ws.bth[ws.m+k+1] = λᶜ[end,feas_ind]+opts.eps_dual;
        # Normalize
        k=normalize_halfplane!(ws.Ath,ws.bth,ws.m+k+1;rhs_offset=opts.eps_gap)-ws.m
        (k<=-1)&& return nothing; # trivially infeasible
    end
    if((j_wit = find_feasible_point(ws,k,opts.use_witnesses)) > 0)
        region.witness = witness_point(ws,j_wit,opts.use_witnesses)
        ws.m+=k; #update model
        region.Lam = λᶜ;
        region.Ath= zeros(prob.n_theta,0); 
        region.bth= zeros(0); 
        region.state=ADD;
        region.start_ind = ws.m;
        region.n_siblings = length(partition)-npart0
        push!(partition,region);
    end
    return nothing 
end
## Spawn region
function spawn_region(region::Region, i::Int64, Ath::Matrix{Float64}, bth::Vector{Float64}, p̂, prob::DualCertProblem; sing_tol=1e-9, cfact=nothing)
    n_active = length(region.AS);
    new_region=Region(copy(region.IS), copy(region.AS),
                      Ath,bth, REMOVE,region.iter+1,
                      region.start_ind,region.add_ind,region.reuse_ind,-1,
                      Array{Float64}(undef,size(region.Lam,1),n_active+sign(i)),
                      BitArray(undef,size(region.ASs).+(0,1)),
                      Array{Float64}(undef,0,0),
                      Array{Float64}(undef,0),
                      copy(region.feas_cons),
                      (zeros(0),NaN),
                      isempty(region.kappa) ? Dict{Symbol,Any}() : deepcopy(region.kappa),
                      zeros(0),region.box,region.box_m,copy(region.warm_WS));
    if(i>0) # add
        region_add_constraint(i,region,new_region,prob;sing_tol,cfact)
    else # remove 
        region_remove_constraint(abs(i),region,new_region,prob,p̂;cfact)
    end
    # Update parent
    new_region.ASs[:, 1:end-1] = region.ASs;
    new_region.ASs[:,end].=.~region.IS;
    return new_region
end
## Update AS & LDL for region
function region_add_constraint(add_ind,src, dest, prob; sing_tol=1e-9, cfact=nothing)
    if(!isnothing(cfact))
        dest.AS,dest.L,dest.D,order = c_add(cfact,src.AS,src.L,src.D,add_ind)
        dest.IS[add_ind] = false;
        for (k,j) in enumerate(order)
            dest.Lam[:,k] .= j > length(src.AS) ? 0.0 : @view src.Lam[:,j]
        end
        haskey(src.kappa, :flops) && flops_add_constraint(src,size(prob.M,1));
        dest.add_ind=add_ind;
        dest.reuse_ind=length(dest.AS)-1;
        return
    end
    m = @view prob.M[:,add_ind];
    b = m'* @view prob.M[:,src.AS]
    bet = m'*m
    dest.L,dest.D=updateLDLadd(src.L,src.D,b',bet;sing_tol);
    # More than n active constraints are always linearly dependent (the pivot might be nonzero due to rounding errors)
    length(dest.D) > prob.n && (dest.D[end] = 0)
    haskey(src.kappa, :flops) && flops_add_constraint(src,size(prob.M,1));
    push!(dest.AS,add_ind);
    dest.IS[add_ind] = false;
    dest.Lam[:,1:end-1].=src.Lam;
    dest.Lam[:,end].=0;
    dest.add_ind=add_ind;
    dest.reuse_ind=length(dest.AS)-1;
end

function region_remove_constraint(rm_ind,src, dest, prob, p̂; cfact=nothing)
    n_active = length(src.AS)
    if(isnothing(cfact))
        dest.L,dest.D=DAQP.updateLDLremove(src.L,src.D,rm_ind);
        deleteat!(dest.AS,rm_ind);
        order = deleteat!(collect(1:n_active),rm_ind)
    else
        dest.AS,dest.L,dest.D,order = c_remove(cfact,src.AS,src.L,src.D,rm_ind)
    end
    haskey(src.kappa, :flops) && flops_remove_constraint(rm_ind,src,n_active)
    dest.IS[src.AS[rm_ind]]=true;
    nr = size(src.Lam,1)
    for (k,j) in enumerate(order)
        if(!isempty(p̂))
            c = p̂[j]/p̂[rm_ind]
            for r in 1:nr
                dest.Lam[r,k] = src.Lam[r,j]-c*src.Lam[r,rm_ind]
            end
        else
            for r in 1:nr
                dest.Lam[r,k] = src.Lam[r,j]
            end
        end
    end
    dest.reuse_ind=rm_ind-1;
end
## Compute slack 
function compute_slack(region,prob::DualCertProblem,ind_cands)
    μ = prob.d[:,ind_cands];
    if(~isempty(region.AS))
        Lam, nr = region.Lam, size(μ,1)
        @inbounds for (c,i) in enumerate(ind_cands), (k,j) in enumerate(region.AS)
            mm = prob.MM[j,i]
            for r in 1:nr
                μ[r,c] += Lam[r,k]*mm
            end
        end
    end
    return μ
end

## Normalize problem to a box -1 ≤ θ ≤ 1
function normalize(prob::Union{DualCertProblem,DualLPCertProblem},P_theta,mpQP)
    # TODO also normalize TH part of P_theta
    prob = deepcopy(prob);
    nth = length(P_theta.lb);
    center = (P_theta.lb+P_theta.ub)/2;
    norm_factors = (P_theta.ub-P_theta.lb)/2;

    prob.d[end:end,:] += center'*prob.d[1:end-1,:];
    mpQP.b[:] += mpQP.W*(center)
    mpQP.f[:] += mpQP.f_theta*(center)

    for i in 1:nth
        prob.d[i,:] *= norm_factors[i];
        mpQP.f_theta[:,i]*=norm_factors[i];
        mpQP.W[:,i]*=norm_factors[i];
    end
    A = P_theta.A
    b = P_theta.b-A'*center
    for i = 1:nth
        A[i,:] .*= norm_factors[i]
    end

    P_theta =(A=A,
              b = b,
              lb = -ones(nth),
              ub = ones(nth));
    return prob, P_theta, mpQP
end
## Slice mpQP
function reduce_mpqp(mpQP, P_theta,ids;slice_vals=[])
    nth = size(mpQP.W,2)
    slice_ids= setdiff(1:nth,ids) #ids to remove 
    if(isempty(slice_vals)) # Default slice at 0
        slice_vals = zeros(length(slice_ids))
    end

    # Reduce the mpQP
    mpQP_new = (H = copy(mpQP.H),
                f = mpQP.f+mpQP.f_theta[:,slice_ids]*slice_vals,
                A = copy(mpQP.A),
                b = mpQP.b+mpQP.W[:,slice_ids]*slice_vals,
                f_theta = mpQP.f_theta[:,ids],
                W = mpQP.W[:,ids],
                H_theta = mpQP.H_theta[ids,ids],
                senses = copy(mpQP.senses),
                bounds_table = copy(mpQP.bounds_table))

    # Reduce the region 
    b_new = isempty(P_theta.b) ? P_theta.b :  P_theta.b + slice_vals'*P_theta.A[slice_ids,:]
    A_new = P_theta.A[ids,:];

    P_theta_new = (A=A_new,
                   b=b_new,
                   lb= P_theta.lb[ids], ub = P_theta.ub[ids])  
    return mpQP_new,P_theta_new
end
