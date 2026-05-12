using DifferentialEquations
using CairoMakie
using Peaks
using LaTeXStrings

function lorenz!(dn,n,p,t)
  σ, r, b = p

  dn[1] = σ*(n[2]-n[1])
  dn[2] = r*n[1]-n[2]-n[1]*n[3]
  dn[3] = n[1]*n[2] - b*n[3]
end

tf = 300.0
tspan = (0.0,tf)

n0 = [0,1,0]
p = [10,28,8/3]

prob = ODEProblem(lorenz!, n0, tspan, p)
sol = solve(prob)
t_points = range(0.0, tf, length=200000)
sol_points = sol(t_points)

x = sol_points[1,:]
y = sol_points[2,:]
z = sol_points[3,:]


pks,vals = findmaxima(z)

x_axis = vals[1:length(vals)-1]
y_axis = vals[2:end]

println(length(x_axis))
fig = Figure(size=(500,500))
ax = Axis(fig[1,1],
          xlabel=L"z_n",
          ylabel=L"z_{n+1}",
          ylabelrotation = 0,
          xlabelsize = 25,
          ylabelsize = 25,
          aspect=DataAspect(),
          limits=(25,50,25,50)
          )
lines!(ax,[25,50],[25,50],color=:black)

scatter!(ax,x_axis,y_axis,color=:black)
save("fig2.png",fig)
