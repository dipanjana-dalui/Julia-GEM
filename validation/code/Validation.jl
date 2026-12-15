"""
I. 
Here we provide a standalone validation for two major function,
   (1) draw_new_trait, and (2) pick_indiv.
These are important functions as they handle the heritability and 
the coefficient of variation respectively.

II. Quantitative geneetics ESS and GEM results
==================================================================

(1) Validation for heritability
dummy population directly, calls draw_new_traits many times across a range
of parent trait values and heritability (h2) settings, logs every call to a
DataFrame, and plots parent trait vs. offspring trait.



What to expect if draw_new_traits is working correctly:
  - h2 = 0.0  -> offspring trait clusters around the population mean (red dotted line),
                 basically ignoring the parent's trait value
  - h2 = 1.0  -> offspring trait tracks the parent's trait almost exactly (black dashed y=x line)
  - h2 in between -> offspring trait is a blend of the two, with more scatter



"""

Random.seed!(42)
using DataFrames, Statistics, Random, Distributions, Plots

# ============================================================== #
#                  I A Narrow Sense Heritability
# ============================================================== #


# adjust according to your acticve environment
# include("/Julia-GEM/src/functions/DrawNewTrait.jl")

no_param   = 1
no_columns = 3
state      = 1  


pop_traits = 0.3 .+ 0.001 .* randn(100)          # 100 fake individuals
genotypes  = rand([0.0, 1.0], 100)
x_dist     = hcat(fill(Float64(state),100), pop_traits, genotypes)
xdist_init_std = std(x_dist[x_dist[:,1].== 1, 2:no_param+1], dims=1)
                
pop_mean_true = mean(pop_traits)

println("dummy population trait mean: ", round(pop_mean_true, digits=2))

 
h2_values = 0.0:0.25:1.0
parent_trait_values  = 0.2 .+ 0.15 .* rand(100)     # range of possible dummy parent phenotypes values\

n_reps = 30           # repeat draws at each point to see stochastic spread

results = DataFrame(h2=Float64[], parent_trait=Float64[],
                    pop_mean=Float64[], offspring_trait=Float64[])

for h2_val in h2_values
    h2 = fill(h2_val, 3, 1)   # dummy h2 matrix; only h2[state, 1] is read by DrawNewTraits
    for pt in parent_trait_values
        parent_traits = [pt, 1.0]   # [quant trait, genotype] -- genotype just passes through
        for _ in 1:n_reps
            out = draw_new_trait(x_dist, parent_traits, h2, no_param, no_columns, state, 1, xdist_init_std )
            push!(results, (h2_val, pt, pop_mean_true, out.offspring_traits[1]))
        end
    end
end

results

plt_h = Plots.plot(layout=(1, length(h2_values)), size=(1500, 500), legend=false)

for (i, h2_val) in enumerate(h2_values)
    sub = results[results.h2 .== h2_val, :]
    Plots.scatter!(plt_h[i], sub.parent_trait, sub.offspring_trait,
             xlabel = "parent trait",
             ylabel = i == 1 ? "offspring trait" : "",
             title = "h2 = $h2_val", markersize=2, alpha=0.35, color=:steelblue,
             label = i == 1 ? "offspring data" : "",
             legend = i == 1 ? :topleft : false,
             left_margin = i == 1 ? 8Plots.mm : 2Plots.mm,
             bottom_margin = 6Plots.mm)
    Plots.plot!(plt_h[i], sub.parent_trait, sub.parent_trait,
          color=:black, linestyle=:dash,
          label = i == 1 ? "y = x" : "")
    hline!(plt_h[i], [pop_mean_true], color=:red, linestyle=:dot,
           label = i == 1 ? "population mean" : "")
end

display(plt_h)

Plots.savefig(plt_h, "drawnewtrait_valid.svg")


#========================================================================#
# 			           I B Pick Individual
#========================================================================#
"""
==================================================================
(2) Validation for coefficient of variation.
Here, we start with the same normal distribition, and sample 100,000 points for 
each varying cv value.  
What to expect if pick_indiv is working correctly:
  - as the CV increases, the distrubution should get wider. 
  ==================================================================
"""

# include("/Julia-GEM/src/functions/PickIndiv.jl")  

x_mean = 0.30    # target mean
x_std  = 0.03    # target std deviation
N      = 100000      # number of samples


cv_values = [ 0.1, 0.25, 0.5, 0.75, 1.0]
colors = [:steelblue, :darkorange, :seagreen, :purple, :crimson]

plt2 = Plots.plot(size=(900, 600), xlabel="trait value", ylabel="count",
                  title="pick_indiv samples across CV values", legend=:topright)

for (i, cv) in enumerate(cv_values)
    new_x_std = x_std * cv
    x_out = pick_indiv(x_mean, new_x_std, N)

    Plots.histogram!(plt2, x_out, bins=50, alpha=0.2, color=colors[i],
               label="cv = $cv")
end

Plots.vline!(plt2, [x_mean], color=:black, linestyle=:dash, linewidth=2, label="target mean")

display(plt2)

Plots.savefig(plt2, "pickindiv_valid.svg")

#========================================================================#
# 			           II QG ESS v GEM 
#========================================================================#
"""
==================================================================
Compaing GEM output with quantitative genetics ESS (Delong and Cressler 2023)

What to expect if pick_indiv is working correctly:
  - The  
  ==================================================================
"""
using  DataFrames

# check to see your slopes and carrying capacities line up with the
# b_max_mu set in config.jl

# initial b_max and d_min at t=0
b_max = 1.8
d_min = 0.3
target_K = 40

bslope = (1.8 - 0.3)/(2*target_K)
b_s = d_s = bslope

# tradeoff_constant = d_min/(b_max)^2
tr_c = 0.3/1.8^2 #or set = 0.09259 from DeLong and Cressler 2023 

# ESS estimate
b_max_avg = 1/(2*tr_c)

# GEM requirements: run your GEM model with the above b_max and d_min as the 
# variance of the starting trait distribution. 
# You can also load the data as a .csv from a previous run.

#mediandf = CSV.read("GEM_trait_median_data_for_ODE_vald.csv", DataFrame)
#vardf = CSV.read("GEM_trait_var_data_for_ODE_vald.csv", DataFrame)

# Load from environment if you just ran the GEM sim
# dataframe for population time series
pop_dat = run_sim.pop_df

# 2 dataframes: mean and variance
trait_dat = run_sim.trait_df

# 3 create the median and variance dataframe 
mediandf = trait_dat.median 
vardf = trait_dat.var

# choosing state 
mediandf = mediandf[mediandf.state_ID .== 1, :]
vardf = vardf[vardf.state_ID .== 1, :]

# picking the right columns and trait ("b_max")
# median
mediantemp = mediandf[:, [:time, :rep, :GEM_ver]]
mediantemp2 = mediandf[:,"b_max"]
median2plot = hcat(mediantemp, mediantemp2)

# variance
vartemp2 = vardf[:,"b_max"]
dftemp = hcat(median2plot, vartemp2, makeunique=true)
rename!(dftemp, :x1 => :median, :x1_1 => :var)
upper_bound = dftemp.median .+ dftemp.var
lower_bound = dftemp.median .- dftemp.var
df2plot = hcat(dftemp, upper_bound, lower_bound, makeunique = true)
rename!(df2plot,:x1 => :upper_bound, :x1_1 => :lower_bound )
    
# Calculate mean and std across replicates for each time point and GEM_ver
mean_df = combine(groupby(df2plot, [:time, :GEM_ver])) do subdf
        (mean_median = mean(subdf.median),
         std_median = std(subdf.median))
end
    mean_df.mean_lower = mean_df.mean_median .- mean_df.std_median
    mean_df.mean_upper = mean_df.mean_median .+ mean_df.std_median

    median_plot = data(df2plot) * mapping(
        :time,
        :median, #this is the median of each b_max trajectory run
    #color = :rep,
        group = :rep => nonnumeric,
        row = :GEM_ver => nonnumeric
    ) *
        visual(Lines, color = (:grey, 0.5))
    var_plot = data(df2plot) * mapping(
        :time,
        :upper_bound,
        :lower_bound,
        group = :rep => nonnumeric,
        row = :GEM_ver => nonnumeric
    )    * visual(Band, color = :lightgrey, alpha=0.5)
    
    mean_band = data(mean_df) * mapping(
        :time,
        :mean_lower,
        :mean_upper,
        row = :GEM_ver => nonnumeric
    ) * visual(Band, color = (:blue, 0.1))
    
    mean_line = data(mean_df) * mapping(
        :time,
        :mean_median,
        row = :GEM_ver => nonnumeric
    ) * visual(Lines, color = :blue, linewidth = 2)


ref_line = mapping([b_max_avg]) * visual(HLines, color = :black, linestyle = :dash, linewidth = 1.5)

tempplot = median_plot + var_plot + mean_band + mean_line + ref_line
finalplot = draw(tempplot, axis=(xlabel="time", ylabel="median trait value"))

# save plot
save("b_max_GEM_ESS_n20.svg", finalplot)
