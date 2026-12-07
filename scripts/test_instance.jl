using OptimalTrainControl
using Plots
using StaticArrays

track = Track(4e3)

train = Train(
    v -> 3,
    v -> -3,
    (6.75e-3, 0., 2e-5),
    0.
)

T = 83.0 # seconds

prob = EETCProblem(T, train, track, 0.1)
sol = solve(prob; atol=0.3)
plot(sol, label = false, xlabel = "Distance (m)", ylabel = "Speed (m/s)")