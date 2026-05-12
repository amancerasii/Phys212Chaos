using DifferentialEquations
using CairoMakie

function lorenz!(dn,n,p,t)
  σ, r, b = p

  dn[1] = σ*(n[2]-n[1])
  dn[2] = r*n[1]-n[2]-n[1]*n[3]
  dn[3] = n[1]*n[2] - b*n[3]
end

tf = 50
tspan = (0.0,tf)

n0 = [-18,5,450]
p = [10,350,8/3]

prob = ODEProblem(lorenz!, n0, tspan, p)
sol = solve(prob)
t_points = range(0.0, tf, length=20000)
sol_points = sol(t_points)

x = sol_points[1,:]
y = sol_points[2,:]
z = sol_points[3,:]
fig = Figure(size=(500,500))
ax = Axis(fig[1,1],
          aspect = DataAspect(),
          limits = (-100,100,260,460),
          xlabel = "x",
          ylabel = "z",
          ylabelrotation = 0
          )
lines!(ax,x,z,color=:black)
tvals = [25]
x1 = [x[t] for t in tvals]
z1 = [z[t] for t in tvals]
dx1 = [x[t+3]-x[t] for t in tvals]
dz1 = [z[t+3]-z[t] for t in tvals]
arrows2d!(ax,x1,z1,dx1,dz1,shaftlength=0,
          align = :center,
          tiplength=200,
          tipwidth=100,color=:black)
save("fig4.png",fig)
