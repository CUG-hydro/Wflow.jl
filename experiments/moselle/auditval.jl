# Repeat the V6 trajectory and count material excess, using the same observer.
const material_val=zeros(Int,6)
function observe_layer!(opt,i,l,u,kv,cap,c)
    @assert cap>0. && c>1. && kv>=0. && isfinite(u+kv+cap+c)
    material_val[1]+=1
    material_val[2]+=(u>cap)
    material_val[3]+=(u-cap>1.e-8)
    material_val[4]+=(u-cap>.01)
    material_val[5]+=(u-cap>.1)
    material_val[6]+=(u-cap>1.)
end
function auditval(es,k,r,m)
    probe=Refine(m,.2,true)
    for ev in es
        testpath(ev,k,r,probe)
    end
    write("material.csv","total,positive,over1e8neg,over001,over01,over1\n"*join(material_val,",")*"\n")
end
auditval(es,k,r,m)
