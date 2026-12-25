# Wflow 1.0.4 src/soil/soil.jl and V4. Preserve scalar order within a cell.
function before5!(model,temperature,config,idx)
    v=model.variables;p=model.parameters
    snow=config.model.snow__flag
    reduction=config.model.soil_infiltration_reduction__flag
    @inbounds for i in idx
        u=sum(@view v.ustorelayerdepth[i][1:p.nlayers[i]])
        s=v.satwaterdepth[i]
        zi=max(0.,p.soilthickness[i]-s/(p.theta_s[i]-p.theta_r[i]))
        t=W.set_layerthickness(zi,p.sumlayers[i],p.act_thickl[i])
        v.zi[i]=zi;v.ustoredepth[i]=u
        v.ustorecapacity[i]=p.soilwatercapacity[i]-s-u
        v.ustorelayerthickness[i]=t
        v.n_unsatlayers[i]=W.number_of_active_layers(t)
        v.total_soilwater_storage[i]=s+u
        v.tsoil[i]=W.soil_temperature(v.tsoil[i],p.w_soil[i],temperature[i])
        red=W.infiltration_reduction_factor(v.tsoil[i],p.cf_soil[i];modelsnow=snow,soil_infiltration_reduction=reduction)
        v.f_infiltration_reduction[i]=red
        v.infiltsoilpath[i],v.infiltexcess[i]=W.infiltration(model.boundary_conditions.water_flux_surface[i],
            p.pathfrac[i],p.infiltcapsoil[i],p.infiltcappath[i],v.ustorecapacity[i],red)
    end
end
function after5!(buf,model,dt,idx)
    v=model.variables;p=model.parameters
    (;potential_soilevaporation,potential_transpiration,water_flux_surface)=model.boundary_conditions
    rootingdepth=W.get_rootingdepth(model)
    @inbounds for i in idx

        potsoilevap = potential_soilevaporation[i]
        # First calculate the evaporation of unsaturated storage into the
        # atmosphere from the upper layer.
        soilevapunsat = W.soil_evaporation_unsatured_store(
            potsoilevap,
            v.ustorelayerdepth[i][1],
            v.ustorelayerthickness[i][1],
            v.n_unsatlayers[i],
            v.zi[i],
            p.theta_s[i] - p.theta_r[i],
        )
        # Ensure that the unsaturated evaporation rate does not exceed the
        # available unsaturated moisture
        soilevapunsat = min(soilevapunsat, v.ustorelayerdepth[i][1])
        # Update the additional atmospheric demand
        potsoilevap -= soilevapunsat
        v.ustorelayerdepth[i] =
            Base.setindex(v.ustorelayerdepth[i], v.ustorelayerdepth[i][1] - soilevapunsat, 1)

        soilevapsat = W.soil_evaporation_satured_store(
            potsoilevap,
            v.n_unsatlayers[i],
            p.act_thickl[i][1],
            v.zi[i],
            p.theta_s[i] - p.theta_r[i],
        )

        v.soilevapsat[i] = soilevapsat
        v.soilevap[i] = soilevapunsat + soilevapsat
        v.satwaterdepth[i] = v.satwaterdepth[i] - soilevapsat
        v.h3[i] = W.feddes_h3(p.h3_high[i], p.h3_low[i], potential_transpiration[i], dt)

        # compute sum of root fraction in unsaturated soil layers and adapt root fraction
        # lowest unsaturated soil layer if water table depth intersects the unsaturated root
        # zone
        sum_rootfraction_unsat = 0.0
        rootfraction_unsat_lowest = 0.0
        for k in 1:v.n_unsatlayers[i]
            # the root fraction is valid for the root length in a soil layer, if zi decreases
            # the root length the root fraction needs to be adapted
            if k == v.n_unsatlayers[i] && v.zi[i] < rootingdepth[i]
                rootlength = min(p.act_thickl[i][k], rootingdepth[i] - p.sumlayers[i][k])
                rootfraction_unsat =
                    p.rootfraction[i][k] * (v.ustorelayerthickness[i][k] / rootlength)
                sum_rootfraction_unsat += rootfraction_unsat
            else
                rootfraction_unsat = p.rootfraction[i][k]
                sum_rootfraction_unsat += rootfraction_unsat
            end
            # rootfraction lowest unsaturated layer
            rootfraction_unsat_lowest = rootfraction_unsat
        end

        actevapustore = 0.0
        for k in 1:v.n_unsatlayers[i]
            # scale rootfraction soil layer unsaturated zone based on sum of rootfraction in
            # unsaturated zone
            if k < v.n_unsatlayers[i]
                rootfraction_unsat = p.rootfraction[i][k]
            else
                rootfraction_unsat = rootfraction_unsat_lowest
            end
            rootfraction_unsat_scaled =
                rootingdepth[i] > 0.0 ?
                max((1.0 / sum_rootfraction_unsat), 1.0) * rootfraction_unsat : 0.0

            vwc = max(
                v.ustorelayerdepth[i][k] / v.ustorelayerthickness[i][k],
                Float64(0.0000001),
            )
            head = W.head_brooks_corey(vwc, p.theta_s[i], p.theta_r[i], p.c[i][k], p.hb[i])
            alpha = W.rwu_reduction_feddes(
                head,
                p.h1[i],
                p.h2[i],
                v.h3[i],
                p.h4[i],
                p.alpha_h1[i],
            )

            availcap = min(
                1.0,
                max(
                    0.0,
                    (rootingdepth[i] - p.sumlayers[i][k]) / v.ustorelayerthickness[i][k],
                ),
            )
            maxextr = v.ustorelayerdepth[i][k] * availcap
            actevapustore_layer =
                min(alpha * rootfraction_unsat_scaled * potential_transpiration[i], maxextr)
            ustorelayerdepth = v.ustorelayerdepth[i][k] - actevapustore_layer
            actevapustore += actevapustore_layer
            v.ustorelayerdepth[i] = Base.setindex(v.ustorelayerdepth[i], ustorelayerdepth, k)
        end

        # transpiration from saturated store
        wetroots = W.scurve(v.zi[i], rootingdepth[i], Float64(1.0), p.rootdistpar[i])
        alpha = W.rwu_reduction_feddes(
            Float64(0.0),
            p.h1[i],
            p.h2[i],
            v.h3[i],
            p.h4[i],
            p.alpha_h1[i],
        )
        restpottrans = potential_transpiration[i] - actevapustore
        actevapsat = min(restpottrans * wetroots * alpha, v.satwaterdepth[i])

        v.ae_ustore[i] = actevapustore
        v.actevapsat[i] = actevapsat
        v.satwaterdepth[i] = v.satwaterdepth[i] - actevapsat
        v.transpiration[i] = actevapustore + actevapsat
        # check soil moisture balance per layer
        ustoredepth_excess = 0.0
        for k in v.n_unsatlayers[i]:-1:1
            ustoredepth_excess = max(
                0.0,
                v.ustorelayerdepth[i][k] -
                v.ustorelayerthickness[i][k] * (p.theta_s[i] - p.theta_r[i]),
            )
            v.ustorelayerdepth[i] = Base.setindex(
                v.ustorelayerdepth[i],
                v.ustorelayerdepth[i][k] - ustoredepth_excess,
                k,
            )
            if k > 1
                v.ustorelayerdepth[i] = Base.setindex(
                    v.ustorelayerdepth[i],
                    v.ustorelayerdepth[i][k - 1] + ustoredepth_excess,
                    k - 1,
                )
            end
        end

        v.actinfilt[i] = v.infiltsoilpath[i] - ustoredepth_excess
        a=water_flux_surface[i]
        path=p.pathfrac[i]
        b,c=W.actual_infiltration_soil_path(a,v.actinfilt[i],path,p.infiltcapsoil[i],p.infiltcappath[i],v.f_infiltration_reduction[i])
        v.actinfiltsoil[i]=b;v.actinfiltpath[i]=c
        v.excesswater[i]=a-v.actinfilt[i]-v.infiltexcess[i]
        v.excesswatersoil[i]=max(a*(1.0-path)-b,0.)
        v.excesswaterpath[i]=max(a*path-c,0.)
        u=sum(@view v.ustorelayerdepth[i][1:p.nlayers[i]])
        v.ustoredepth[i]=u
        v.ustorecapacity[i]=p.soilwatercapacity[i]-v.satwaterdepth[i]-u
        if v.n_unsatlayers[i] > 0
            ksat = W.hydraulic_conductivity_at_depth(
                p.kv_profile,
                p.kvfrac,
                v.zi[i],
                i,
                v.n_unsatlayers[i],
            )
            maxcapflux =
                max(0.0, min(ksat, v.ae_ustore[i], v.ustorecapacity[i], v.satwaterdepth[i]))

            if v.zi[i] > rootingdepth[i]
                capflux =
                    maxcapflux *
                    W.pow(1.0 - min(v.zi[i], p.cap_hmax[i]) / (p.cap_hmax[i]), p.cap_n[i])
            else
                capflux = 0.0
            end

            netcapflux = capflux
            actcapflux = 0.0
            for k in v.n_unsatlayers[i]:-1:1
                toadd = min(
                    netcapflux,
                    max(
                        v.ustorelayerthickness[i][k] * (p.theta_s[i] - p.theta_r[i]) -
                        v.ustorelayerdepth[i][k],
                        0.0,
                    ),
                )
                v.ustorelayerdepth[i] =
                    Base.setindex(v.ustorelayerdepth[i], v.ustorelayerdepth[i][k] + toadd, k)
                netcapflux -= toadd
                actcapflux += toadd
            end
            v.actcapflux[i] = actcapflux
        else
            v.actcapflux[i] = 0.0
        end
        v.actleakage[i]=max(0.,min(p.maxleakage[i],min(v.satwaterdepth[i],buf.deep[i])))
        v.recharge[i]=v.transfer[i]-v.actcapflux[i]-v.actleakage[i]-v.actevapsat[i]-v.soilevapsat[i]
    end
end
function drain5!(model,w::Tiles,idx)
    p=model.parameters;v=model.variables
    a=w.data
    fill!(@view(v.transfer[idx]),0.)
    maxm=maximum(@view v.n_unsatlayers[idx])
    for m in 1:maxm
        @inbounds for i in idx
            v.n_unsatlayers[i]<m && continue
            thick=v.ustorelayerthickness[i]
            z=cumsum(thick)[m]
            cap=thick[m]*(p.theta_s[i]-p.theta_r[i])
            kv=W.hydraulic_conductivity_at_depth(p.kv_profile,p.kvfrac,z,i,m)
            u=v.ustorelayerdepth[i][m]+(m==1 ? v.infiltsoilpath[i] : v.transfer[i])
            c=p.c[i][m]
            if u<=0.
                v.transfer[i]=0.
                v.ustorelayerdepth[i]=Base.setindex(v.ustorelayerdepth[i],0.,m)
                continue
            end
            st=kv*min(W.pow(u/cap,c),1.)
            f=min(st,max(0.,u-cap))
            u-=f
            n=Int(cld(min(st-f,u),0.2))
            if n<8
                finish_store!(v,Store(i,n,u,f,n>0 ? kv/n : 0.,cap,c),m)
            else
                e=63-leading_zeros(n);b=min(128,4*e+(n>>(e-2)))
                j=(w.counts[b]+=1)
                a[j,b]=reinterpret(Float64,i);a[8+j,b]=reinterpret(Float64,n)
                a[16+j,b]=u;a[24+j,b]=f;a[32+j,b]=kv/n;a[40+j,b]=cap;a[48+j,b]=c
                j==8 && drain4!(w,v,m,b,8)
            end
        end
        for b in eachindex(w.counts)
            w.counts[b]==0 || drain4!(w,v,m,b,w.counts[b])
        end
    end
    nothing
end

function land5!(block,buf,model,
    routing,
    domain,
    config,
    dt,
)
    (; parameters) = domain.land
    (; glacier, snow, interception, runoff, soil, demand, allocation, atmospheric_forcing) =
        model

    W.update!(interception, atmospheric_forcing)

    W.update_boundary_conditions!(snow, (; interception))
    W.update!(snow, atmospheric_forcing)
    if config.model.snow_gravitational_transport__flag
        snow4!(buf,snow, domain.land)
    end

    W.update!(glacier, atmospheric_forcing)

    W.update_boundary_conditions!(
        runoff,
        (; glacier, snow, interception),
        routing,
        domain.river.network,
    )
    W.update!(runoff, atmospheric_forcing, parameters)

    if W.do_water_demand(config)
        (; potential_transpiration) = soil.boundary_conditions
        (; h3_high, h3_low) = soil.parameters
        potential_transpiration .= W.get_potential_transpiration(interception)
        @. soil.variables.h3 = W.feddes_h3(h3_high, h3_low, potential_transpiration, dt)
    end
    W.update_water_demand!(demand, soil)
    W.update_water_allocation!(allocation, demand, routing, domain, dt)

    W.soil_fraction!(soil, glacier, parameters)
    boundary4!(
        soil,
        atmospheric_forcing,
        (; interception, runoff, demand, allocation),
    )

    n=length(soil.variables.zi)
    for start=1:block:n
        idx=start:min(n,start+block-1)
        before5!(soil,atmospheric_forcing.temperature,config,idx)
        drain5!(soil,buf.buf,idx)
        after5!(buf,soil,dt,idx)
    end
    v=soil.variables
    v.actevap .= v.soilevap .+ v.transpiration .+ runoff.variables.ae_openw_r .+ runoff.variables.ae_openw_l .+ W.get_evaporation(demand.paddy)
    @. soil.variables.actevap += interception.variables.interception_rate
    return nothing
end
