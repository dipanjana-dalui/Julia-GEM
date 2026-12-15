# ======================================================================
#           1.   MODEL 
# ======================================================================
"""
This part does not run when you call the code. This space is provided for 
the user to write down their model and refer to it when needed. 

Define your model here:
dNdt := the derivative value
N := integer state value
p := parameters: (b_max, d_min, b_s, d_s)
t := time

ODE for birth-death logistic: 
dNdt = r_max * N * (1 - N / K) 

constants:
r_max = b_max-d_min
K = floor(vec((b_max - d_min)/(b_s + d_s))[1])

list of traits (these will be unique to your system. One may 
also have parameters that are not traits under selection.)
b_max: maximum birth rate
d_min: minimum death rate
b_s: density dependence of birth
d_s: density dependence of death
"""


#Define the problem
function logistic_mod!(du, u, p, t)
    r, K = p
    du[1] = r * u[1] * (1 - u[1] /K) 
end

# initial paramaters 
b_max = 4.0
d_min = 1.0
b_s = 0.0012
d_s = 1e-5

r = b_max-d_min
K = floor((b_max - d_min)/(b_s + d_s))

#Setup
tspan = (0.0, 50.0)
u0 = [10]
p = (r,K)


#Pass to solver
prob = ODEProblem(logistic_mod!, u0, tspan, p)
sol = solve(prob, Tsit5())

Plots.plot(sol)


p = pop_plot(pop_data = run_sim.pop_df, stateID = 1, add_mean = true)

for ae in p.grid                    
    lines!(ae.axis, sol.t, first.(sol.u);
           color = :red, linewidth = 3, linestyle = :dash, label = "ODE")
end

elements = [
    LineElement(color = (:grey, 0.5), linewidth = 2),
    LineElement(color = :blue,        linewidth = 2),
    LineElement(color = :red,         linewidth = 3, linestyle = :dash),
]
labels = ["GEM replicates", "GEM mean", "ODE solution"]

Legend(p.figure[end+1, :], elements, labels;
       orientation = :horizontal, tellheight = true, framevisible = false)

display(p)

#save("pop_plot_ODE_validation_sep29.svg", p)