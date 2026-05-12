using DifferentialEquations
using CairoMakie

function lorenz!(dn,n,p,t)
  σ, r, b = p

  dn[1] = σ*(n[2]-n[1])
  dn[2] = r*n[1]-n[2]-n[1]*n[3]
  dn[3] = n[1]*n[2] - b*n[3]
end

tf = 100
tspan = (0.0,tf)

n0 = [0,1,0]
p = [10,28,8/3]

prob = ODEProblem(lorenz!, n0, tspan, p)
sol = solve(prob)
t_points = range(0.0, tf, length=20000)
sol_points = sol(t_points)

println(length(sol_points))

x = sol_points[1,1:16000]
z = sol_points[3,1:16000]


fig = Figure(size=(600,600))
ax = Axis(fig[1,1],aspect = DataAspect(),
          ylabelrotation = 0,
          xlabel="x",ylabel="z")
lines!(ax,x,z,color=:black)

tvals = [40,106,14590]
x1 = [x[t] for t in tvals]
z1 = [z[t] for t in tvals]
dx1 = [x[t+1]-x[t] for t in tvals]
dz1 = [z[t+1]-z[t] for t in tvals]
arrows2d!(ax,x1,z1,dx1,dz1,shaftlength=0,
          align = :center,normalize=true,
          tipwidth=5,color=:black)
save("fig1.png", fig)
