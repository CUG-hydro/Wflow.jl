const chainlib9=joinpath(@__DIR__,"chain9.so")
run(`gcc -O3 -fPIC -shared -ffp-contract=off -mavx512f -mavx512dq -funroll-loops chain9.c -o $chainlib9`)
function slope9!(model,domain,dt,p)
    (;h,q,q_av,storage,qin,qin_av,qlat,to_river)=model.variables
    (;surface_flow_width,flow_length)=domain.parameters
    ds=model.timestepping.dt_fixed
    hist=p.history;ns=size(hist,1)
    beta=model.parameters.beta
    @assert beta==0.6 && !model.timestepping.adaptive && dt==ds*ns && length(q)==length(p.nodes)
    copyto!(model.parameters.alpha_term,p.alphaterm)
    alpha=copyto!(model.parameters.alpha,p.alpha)
    z=p.z;out=p.out;div=p.diverted
    @inbounds for b=1:length(p.bounds)-1
        offset=p.bounds[b]-1
        n=p.bounds[b+1]-1-offset
        for l=1:n
            j=offset+l;v=p.nodes[j]
            w=surface_flow_width[v]
            z[l,1]=q[v];z[l,2]=W.pow(q[v],beta)
            z[l,3]=ds/flow_length[v];z[l,4]=alpha[v]
            lat=model.boundary_conditions.inwater[v]/flow_length[v]
            qlat[v]=lat;z[l,5]=lat;z[l,6]=ds*lat
            for s=1:ns
                z[l,6+s]=0.;div[s]=0.
            end
            for e=p.ptr[j]:p.ptr[j+1]-1
                f=p.frac[e];u=p.source[e]
                for s=1:ns
                    y=hist[s,u]
                    div[s]+=y*f
                    if w>0.
                        z[l,6+s]+=y*(1.0-f)
                    end
                end
            end
            insum=divsum=0.
            for s=1:ns
                insum+=z[l,6+s]*ds
                divsum+=div[s]*ds
            end
            qin[v]=z[l,6+ns];qin_av[v]=insum/dt;to_river[v]=divsum/dt
        end
        flags=ccall((:chain9,chainlib9),Cuint,(Ptr{Float64},Cint,Ptr{Float64},Cint),z,ns,out,n)
        for l=1:n
            j=offset+l;v=p.nodes[j];w=surface_flow_width[v];dx=flow_length[v]
            if !iszero(flags & (1<<(l-1)))
                x=z[l,1];xp=z[l,2]
                for s=1:ns
                    x,xp=wave2(z[l,6+s],x,z[l,5],alpha[v],beta,ds,dx,xp)
                    out[l,s]=x
                end
                out[l,ns+1]=xp
            end
            total=0.;slot=p.slot[j]
            for s=1:ns
                if slot!=0
                    hist[s,slot]=out[l,s]
                end
                total+=out[l,s]*ds
            end
            q[v]=out[l,ns];q_av[v]=total/dt
            if w>0.
                h[v]=alpha[v]*out[l,ns+1]/w
            end
            storage[v]=dx*w*h[v]
        end
    end
end

function river9!(model,domain,clock,plan)
    (;reservoir,inwater,external_inflow,abstraction)=model.boundary_conditions
    (;alpha_term,mannings_n,beta,alpha_pow,alpha,bankfull_depth)=model.parameters
    (;slope,flow_width,flow_length)=domain.river.parameters
    (;qlat,q,h,storage,qin,qin_av,q_av)=model.variables
    dt=W.tosecond(clock.dt);ds=model.timestepping.dt_fixed
    z=plan.z;out=plan.out;hist=plan.hist;ns=size(hist,1)
    if any(<(0.),external_inflow) || any(<(0.),reservoir.boundary_conditions.external_inflow)
        return river2!(model,domain,clock,plan.cache)
    end
    @assert !model.timestepping.adaptive && dt==ns*ds && beta==0.6
    @. alpha_term=W.pow(mannings_n/sqrt(slope),beta)
    @. alpha=alpha_term*W.pow(flow_width+bankfull_depth,alpha_pow)
    @. qlat=inwater/flow_length
    W.set_flow_vars!(model)
    W.set_reservoir_vars!(reservoir)
    W.update_index_hq!(reservoir,clock)
    rb=reservoir.boundary_conditions
    ids=domain.river.network.reservoir_indices
    @inbounds for group in plan.groups,j=1:32:length(group)
        lanes=min(32,length(group)-j+1)
        for l=1:lanes
            v=group[j+l-1];dx=flow_length[v]
            lat=qlat[v]+(external_inflow[v]/dx-abstraction[v]/dx)
            z[l,1]=q[v];z[l,2]=W.pow(q[v],beta);z[l,3]=ds/dx
            z[l,4]=alpha[v];z[l,5]=lat;z[l,6]=ds*lat
            up=plan.src[v];p=plan.parent[v]
            for s=1:ns
                z[l,6+s]=0.
            end
            for u in up
                for s=1:ns
                    z[l,6+s]+=hist[s,u]
                end
            end
            total=0.
            for s=1:ns
                if p!=0
                    z[l,6+s]=hist[s,p]+z[l,6+s]
                end
                total+=z[l,6+s]*ds
            end
            qin_av[v]=total;qin[v]=z[l,ns+6]
        end
        mask=ccall((:chain9,chainlib9),Cuint,(Ptr{Float64},Cint,Ptr{Float64},Cint),z,ns,out,lanes)
        for l=1:lanes
            v=group[j+l-1];dx=flow_length[v]
            if !iszero(mask & (1<<(l-1)))
                x=z[l,1];xp=z[l,2]
                for s=1:ns
                    x,xp=wave2(z[l,s+6],x,z[l,5],alpha[v],beta,ds,dx,xp)
                    out[l,s]=x
                end
                out[l,ns+1]=xp
            end
            total=0.;id=ids[v]
            for s=1:ns
                x=out[l,s];total+=x*ds
                if id!=0
                    net=x+rb.inflow_overland[id]+rb.inflow_subsurface[id]+rb.external_inflow[id]
                    W.update!(reservoir,id,net,ds,dt)
                    hist[s,v]=reservoir.variables.outflow[id]
                else
                    hist[s,v]=x
                end
            end
            q[v]=out[l,ns];q_av[v]=total
            h[v]=alpha[v]*out[l,ns+1]/flow_width[v]
            storage[v]=dx*flow_width[v]*h[v]
        end
    end
    W.average_reservoir_vars!(reservoir,dt)
    W.average_flow_vars!(model,dt)
    qin_av ./= dt
    nothing
end

struct Route9{B};mode::Int;parts::Vector{Float64};block::Int;plan::Layout32;cache::River32;buf::Memory4{B};end
Base.show(io::IO,::Route9)=print(io,"Route9")
function (opt::Route9)(m,times,data,target)
    t=time_ns()
    (;clock,routing,domain,config,land,mass_balance)=m
    (;soil,runoff,allocation)=land
    (;overland_flow,river_flow,subsurface_flow)=routing
    W.advance!(clock)
    foreach(copyto!,target,data)
    W.storage_prev!(m,mass_balance)
    dt=W.tosecond(clock.dt)
    times[1]+=(time_ns()-t)*1e-9;t=time_ns()
    land9!(opt,opt.block,opt.buf,land,routing,domain,config,dt)
    times[2]+=(time_ns()-t)*1e-9;t=time_ns()
    @assert !W.do_water_demand(config)
    recharge=subsurface_flow.boundary_conditions.recharge
    recharge .= soil.variables.recharge
    recharge .*= domain.land.parameters.flow_width .* 0.001 .* (W.tosecond(W.BASETIMESTEP)/dt)
    subsurface_flow.variables.zi .= soil.variables.zi ./ 1000.0
    W.kh_layered_profile!(soil,subsurface_flow,soil.parameters.kv_profile,dt)
    z=time_ns()
    opt.parts[1]+=(z-t)*1e-9
    if opt.mode==0
        W.update!(subsurface_flow,domain.land,clock.dt/W.BASETIMESTEP)
    else
        ssf9!(subsurface_flow,domain.land,clock.dt/W.BASETIMESTEP,opt.buf,opt.mode)
    end
    opt.parts[2]+=(time_ns()-z)*1e-9;z=time_ns()
    post4!(soil,(;runoff,land.demand,subsurface_flow))
    opt.parts[3]+=(time_ns()-z)*1e-9
    times[3]+=(time_ns()-t)*1e-9;t=time_ns()
    lateral_fast!(overland_flow,soil,allocation,domain,config,dt)
    slope9!(overland_flow,domain.land,dt,opt.plan)
    times[4]+=(time_ns()-t)*1e-9;t=time_ns()
    river_fast!(river_flow,runoff,overland_flow,subsurface_flow,domain,dt)
    river9!(river_flow,domain,clock,opt.cache)
    times[5]+=(time_ns()-t)*1e-9;t=time_ns()
    W.update_total_water_storage!(m)
    W.compute_mass_balance!(m,mass_balance)
    times[6]+=(time_ns()-t)*1e-9
    nothing
end


function Route9(m,mode=0;block=1024)
    validate9(m)
    @assert block>0 && mode in 0:2
    Route9(mode,zeros(3),block,Layout32(m),River32(m),Memory4(m,Tiles()))
end
