function lateral_fast!(land,soil,alloc,domain,config,dt)
    @assert !config.model.drain__flag
    lateral_array!(land.boundary_conditions.inwater,soil.variables.net_runoff,W.get_nonirrigation_returnflow(alloc),domain.land.parameters.area,dt)
end
@noinline function lateral_array!(dst,net,r,area,dt)
    @. dst=(net+r)*area*0.001/dt+0.0
end
function river_fast!(river,runoff,over,sub,domain,dt)
    sec=W.tosecond(W.BASETIMESTEP)
    river_array!(river.boundary_conditions.inwater,sub.variables.to_river,over.variables.to_river,runoff.variables.net_runoff_river,domain.land.parameters.area,W.get_nonirrigation_returnflow(river.allocation),domain.river.parameters.cell_area,domain.river.network.land_indices,sec,dt)
    res=river.boundary_conditions.reservoir
    if res!==nothing
        b=res.boundary_conditions
        @inbounds for (i,j) in enumerate(domain.reservoir.network.land_indices)
            b.inflow_overland[i]=over.variables.q_av[j]
            b.inflow_subsurface[i]=sub.variables.ssf[j]/sec
        end
    end
end
@noinline function river_array!(dest,s,o,net,area,r,cells,ids,sec,dt)
    @inbounds for (i,j) in enumerate(ids)
        dest[i]=s[j]/sec+o[j]+net[j]*area[j]*0.001/dt+r[i]*0.001*cells[i]/dt
    end
end
