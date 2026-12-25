function after6!(buf,model,dt,idx)
    v=model.variables;p=model.parameters
    (;potential_soilevaporation,potential_transpiration,water_flux_surface)=model.boundary_conditions
    rootingdepth=W.get_rootingdepth(model)
    @inbounds for i in idx

        depth=v.ustorelayerdepth[i]
        potsoilevap = potential_soilevaporation[i]
        # First calculate the evaporation of unsaturated storage into the
        # atmosphere from the upper layer.
        soilevapunsat = W.soil_evaporation_unsatured_store(
            potsoilevap,
            depth[1],
            v.ustorelayerthickness[i][1],
            v.n_unsatlayers[i],
            v.zi[i],
            p.theta_s[i] - p.theta_r[i],
        )
        # Ensure that the unsaturated evaporation rate does not exceed the
        # available unsaturated moisture
        soilevapunsat = min(soilevapunsat, depth[1])
        # Update the additional atmospheric demand
        potsoilevap -= soilevapunsat
        depth =
            Base.setindex(depth, depth[1] - soilevapunsat, 1)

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
            p.rootfraction[i][k]==0.0 && continue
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
                depth[k] / v.ustorelayerthickness[i][k],
                Float64(0.0000001),
            )
            # Certified wet plateau for this configuration. For S >= 0.55,
            # c <= 14.2, the Brooks-Corey head is >= -10 / 0.55^5.6 > -285.
            # This is above h3 <= -400. No pressure diagnostic is stored.
            alpha = if vwc >= 0.55*(p.theta_s[i]-p.theta_r[i])
                1.0
            else
                head=W.head_brooks_corey(vwc,p.theta_s[i],p.theta_r[i],p.c[i][k],p.hb[i])
                W.rwu_reduction_feddes(head,p.h1[i],p.h2[i],v.h3[i],p.h4[i],p.alpha_h1[i])
            end

            availcap = min(
                1.0,
                max(
                    0.0,
                    (rootingdepth[i] - p.sumlayers[i][k]) / v.ustorelayerthickness[i][k],
                ),
            )
            maxextr = depth[k] * availcap
            actevapustore_layer =
                min(alpha * rootfraction_unsat_scaled * potential_transpiration[i], maxextr)
            ustorelayerdepth = depth[k] - actevapustore_layer
            actevapustore += actevapustore_layer
            depth = Base.setindex(depth, ustorelayerdepth, k)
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
                depth[k] -
                v.ustorelayerthickness[i][k] * (p.theta_s[i] - p.theta_r[i]),
            )
            depth = Base.setindex(
                depth,
                depth[k] - ustoredepth_excess,
                k,
            )
            if k > 1
                depth = Base.setindex(
                    depth,
                    depth[k - 1] + ustoredepth_excess,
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
        u=sum(@view depth[1:p.nlayers[i]])
        v.ustoredepth[i]=u
        v.ustorecapacity[i]=p.soilwatercapacity[i]-v.satwaterdepth[i]-u
        if v.n_unsatlayers[i] > 0 && v.zi[i]>rootingdepth[i] && v.ae_ustore[i]>0.0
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
                        depth[k],
                        0.0,
                    ),
                )
                depth =
                    Base.setindex(depth, depth[k] + toadd, k)
                netcapflux -= toadd
                actcapflux += toadd
            end
            v.actcapflux[i] = actcapflux
        else
            v.actcapflux[i] = 0.0
        end
        v.ustorelayerdepth[i]=depth
        v.actleakage[i]=max(0.,min(p.maxleakage[i],min(v.satwaterdepth[i],buf.deep[i])))
        v.recharge[i]=v.transfer[i]-v.actcapflux[i]-v.actleakage[i]-v.actevapsat[i]-v.soilevapsat[i]
    end
end

function checksoil6(m)
    p=m.land.soil.parameters
    @assert all(==(1.),p.alpha_h1) && all(==(-10.),p.hb)
    @assert all(==(-400.),p.h3_high) && all(==(-1000.),p.h3_low) && all(<(-1000.),p.h4)
    @assert all(p.theta_s.>p.theta_r)
    @assert all(3.0<p.c[i][j]<=14.2 && p.rootfraction[i][j]>=0. for i in eachindex(p.c) for j=1:p.nlayers[i])
    nothing
end
