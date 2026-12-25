include("combined9.jl")
combined9=Combined9(v9,cached9.bank)
paired4(es,warm,k,r,(v9,combined9),("v9","combined"),"combined9.csv";reps=1)
trials78(es,warm,k,r,(v6,v9,route9,combined9,reference_step!),("v6","v9","route9","combined","native"),"final9.csv")
