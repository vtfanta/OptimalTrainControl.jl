using OptimalTrainControl
using StaticArrays
using Test

@testset "Track utilities" begin
    t = Track(
        1e3;
        altitude = 100.0,
        x_gradient = [0.0, 200.0, 500.0],
        gradient = [0.0, 1.0, 2.0],
        x_speedlimit = [0.0, 30.0, 600.0],
        speedlimit = [80., 85., 95.]
    )

    @test gradient(t, 94) ≈ 0
    @test gradient(t, 0) ≈ 0
    @test gradient(t, t.length) ≈ 2
    @test gradient(t, 250) ≈ 1
    @test gradient(t, 700) ≈ 2
    @test speedlimit(t, 20) ≈ 80
    @test speedlimit(t, 50) ≈ 85
    @test speedlimit(t, 700) ≈ 95
    @test speedlimit(t, 0) ≈ 80
    @test speedlimit(t, t.length) ≈ 95

    # check if track bounds checked correctly
    @test isvalidposition(t, -0.1) == false
    @test isvalidposition(t, t.length+1) == false
    @test isvalidposition(t, 10)

    @test altitude(t, 50) ≈ t.altitude
    @test altitude(t, 250) ≈ t.altitude + 50
    @test altitude(t, 600) ≈ t.altitude + 300 + 200
    @test altitude(t, t.length) ≈ t.altitude + 300 + 2*500

    @test all(segmentize!(t) .≈ [0,30,200,500,600])

    @test g(t, 250) ≈ -9.81*sqrt(2)/2
end

@testset "Train utilities" begin
    train = Train(
        v -> 1/v,
        v -> -1/v,
        (0.00675, 0.0, 0.00005),
        0.2
    )

    @test r(train, 15) ≈ 0.018
end

@testset "Time-optimal train control, flat track" begin
    train = Train(
        U̅ = v -> 3/v,
        U̲ = v -> -3/v,
        r = (6.75e-3, 0., 5e-5)
    )

    track = Track(
        300.;
        altitude = 100.,
        x_gradient = [0.0],
        gradient = [0.]
    )

    timeprob = TOTCProblem(train, track)

    sol = solve(timeprob)
    T_end = sol.odesol.u[end][1]
    @test isapprox(T_end, 40.; atol=0.1)
end

@testset "Time-optimal train control, wavy track" begin
    train = Train(
            U̅ = v -> 3/v,
            U̲ = v -> -3/v,
            r = (6.75e-3, 0., 5e-5)
        )

    track = Track(
        300.;
        altitude = 100.,
        x_gradient = collect(0.:1.:300.),
        gradient = 5e-2*sin.(collect(0.:1.:300.)./20.)
    )

    timeprob = TOTCProblem(;train, track)

    sol = solve(timeprob)

    @test isapprox(sol.odesol[1,end], 40.70; atol = 0.1)
end

@testset "Energy-efficient train control, flat track" begin
    T = 800.
    
    train = Train(
            U̅ = v -> 3/v,
            U̲ = v -> -3/v,
            r = (6.75e-3, 0., 5e-5)
        )

    track = Track(5e3)

    prob = EETCProblem(T, train, track)
    sol = solve(prob)
    
    @test isapprox(sol.odesol[1,end], T; atol = 5.)
    @test isapprox(sol.odesol[2,end], 1.; atol = 0.1)
end

@testset "TTOBench JSON loading" begin
    if isfile("./test/CH_Fribourg_Bern.json")
        loaded_track = load_ttobench_track("./test/CH_Fribourg_Bern.json")
    elseif isfile("../test/CH_Fribourg_Bern.json")
        loaded_track = load_ttobench_track("../test/CH_Fribourg_Bern.json")
    else
        error("Test file not found.")
    end
    
    @test length(loaded_track) == 31240.7
    
    @test gradient(loaded_track, 3000) == 0.
    @test gradient(loaded_track, 6100) ≈ 1.7 / 1000
    
    @test speedlimit(loaded_track, 8000) ≈ 105 / 3.6

    @test loaded_track.altitude ≈ 630.
    @test altitude(loaded_track, 0) ≈ 630.
    @test altitude(loaded_track, 222.7) ≈ 630 - 2.4 / 1000 * 222.7
end

@testset "Finding potential singular segments" begin
    
    # with speed limits
    track = Track(
        5e3;
        altitude = 10.,
        x_gradient = [0., 2e3, 3e3, 4e3],
        gradient = [0., 35/1e3, 0., -35/1e3],
        x_speedlimit = [0., 1e3, 2.5e3],
        speedlimit = [9., 30., 15.]
    )

    train = Train(
        v -> 1/v,
        v -> -1/v,
        (1e-2, 0., 1.5e-5),
        0.6
    )

    prob = EETCProblem(500., train, track)

    ports = hold_segments!(prob, 10.)
    W = calculate_W(prob, 10.)
    
    @test length(ports) == 3    # TODO change later if start and finish segments are included
    @test ports[1].mode == HoldP_SL
    @test all(getproperty.(filter(p -> p.mode == HoldP, ports), :speed) .== 10.)
    @test all(getproperty.(filter(p -> p.mode == HoldR, ports), :speed) .== W)
    @test ports[3].mode == HoldR
    @test ports[2].speed == 10.
    @test ports[1].speed == speedlimit(track, (ports[1].start + ports[1].finish) / 2)
    @test ports[2].start == ports[1].finish

    # without speed limits
    track = Track(
        5e3;
        altitude = 10.,
        x_gradient = [0., 2e3, 3e3, 4e3],
        gradient = [0., 35/1e3, 0., -35/1e3]
    )

    train = Train(
        v -> 1/v,
        v -> -1/v,
        (1e-2, 0., 1.5e-5),
        0.6
    )

    prob = EETCProblem(500., train, track)

    ports = hold_segments!(prob, 10.)
    
    @test length(ports) == 2    # TODO change later if start and finish segments are included
    @test ports[1].mode == HoldP
    @test ports[2].mode == HoldR
    @test ports[1].start == track.x_gradient[1]
end

@testset "Types" begin
    track = Track(
        5e3;
        altitude = 10.,
        x_gradient = [0., 2e3, 3e3, 4e3],
        gradient = [0., 35/1e3, 0., -35/1e3]
    )
    xs = [10., 2.5e3, 4.2e3]
    # to test broadcasting over Track
    @test gradient.(track, xs) ≈ [0., 0.035, -0.035]
    
    # to test ConcreteControlFunction
    eetcprob = EETCProblem(
        500.,
        Train(
            v -> 1/v,
            v -> -1/v,
            (1e-2, 0., 1.5e-5),
            0.6
        ),
        Track(
            5e3;
            altitude = 10.,
            x_gradient = [0., 2e3, 3e3, 4e3],
            gradient = [0., 35/1e3, 0., -35/1e3]
        )
    )
    
    V, W = 10., 13.
    Es = [0.1]
    curr_phase = MaxP
    pars = EETCSimParams(eetcprob, V, W, Es, curr_phase)
    s = SA[0., 3.]
    xspan = (0., 100.)
    otc_sol = OptimalTrainControl.simulate_regular_forward(pars, xspan, s)
    u = OptimalTrainControl.ConcreteControlFunction(
        [0., 10., 20.],
        [MaxP, Coast, MaxB],
        otc_sol.odesol,
        eetcprob.train
    )
    @test u(0.) ≈ eetcprob.train.U̅(s[2])
    @test u(15.) ≈ 0.
    @test u(30.) ≈ eetcprob.train.U̲(otc_sol.odesol(30.)[2])
end

@testset "Simulation utils" begin
    eetcprob = EETCProblem(
        500.,
        Train(
            v -> 1/v,
            v -> -1/v,
            (1e-2, 0., 1.5e-5),
            0.6
        ),
        Track(
            5e3;
            altitude = 10.,
            x_gradient = [0., 2e3, 3e3, 4e3],
            gradient = [0., 35/1e3, 0., -35/1e3]
        )
    )
    
    V, W = 10., 13.
    Es = [0.1]
    curr_phase = MaxP
    pars = EETCSimParams(eetcprob, V, W, Es, curr_phase)
    s = SA[0., 3.]
    x = 1.1e3
    @test OptimalTrainControl._odefun(s, pars, x) ≈ SA[1/s[2], (eetcprob.train.U̅(s[2]) - r(eetcprob.train, s[2]) + g(eetcprob.track, x)) / s[2]]
    @test OptimalTrainControl.calculate_η(s, x, pars) ≈ (E(eetcprob.train, pars.V, s[2]) + Es[end]) / (eetcprob.train.U̅(s[2]) -r(eetcprob.train, s[2]) + g(eetcprob.track, x))

    pars.current_phase = MaxB
    @test OptimalTrainControl._odefun(s, pars, x) ≈ SA[1/s[2], (eetcprob.train.U̲(s[2]) - r(eetcprob.train, s[2]) + g(eetcprob.track, x)) / s[2]]

    pars.current_phase = Coast
    @test OptimalTrainControl._odefun(s, pars, x) ≈ SA[1/s[2], ( - r(eetcprob.train, s[2]) + g(eetcprob.track, x)) / s[2]]
    @test OptimalTrainControl.calculate_η(s, x, pars) ≈ (E(eetcprob.train, pars.V, s[2]) + Es[end]) / (-r(eetcprob.train, s[2]) + g(eetcprob.track, x))
    
    @test sign(OptimalTrainControl.calculate_η(s, 1.999e3, pars)) == sign(OptimalTrainControl.calculate_η(s, 2.001e3, pars))
    

end
@testset "Flat track with speed limits: port linking (scripts/new_flat_speedlimits.jl)" begin
    include(joinpath(@__DIR__, "..", "scripts", "new_flat_speedlimits.jl"))

    train_l = Train(v -> 1/v, v -> -1/v, (1e-2, 0., 1.5e-5), 0.3)
    V, v₀, vf = 15.0, 1.0, 1.0

    # full 50 km instance
    track_l = Track(50e3; speedlimit=[40, 30, 13, 30., 40], x_speedlimit=[0, 10e3, 20e3, 30e3, 40e3])
    ports = find_ports_flat(track_l, train_l, V, v₀, vf)
    @test length(ports) == 5
    chain, graph, link_data = build_link_chain(ports, train_l, V, track_l; verbose=false)
    @test chain == [1, 2, 3, 4, 5]

    # individual links of the chain: shooting values and terminal conditions
    l12 = link_data[(1, 2)]   # start -> HoldP (MaxP, η₀)
    @test l12.value ≈ 0.092062 atol=1e-3
    @test l12.entry_x ≈ 1307.7 atol=1.0
    @test l12.odesol[2, end] ≈ 15.0 atol=0.05

    l23 = link_data[(2, 3)]   # HoldP -> HoldP_SL (coast exit x₀)
    @test l23.value ≈ 17837.9 atol=1.0
    @test l23.entry_x ≈ 20000.0 atol=1.0
    @test l23.odesol[2, end] ≈ 13.0 atol=0.05

    l34 = link_data[(3, 4)]   # HoldP_SL -> HoldP (MaxP with η jump)
    @test l34.value ≈ 0.0030823 atol=1e-5
    @test l34.odesol[2, end] ≈ 15.0 atol=0.05
    @test abs(l34.odesol[3, end]) < 1e-6

    l45 = link_data[(4, 5)]   # HoldP -> finish (coast exit x₀)
    @test l45.value ≈ 41974.2 atol=1.0
    @test l45.odesol[2, end] ≈ 1.0 atol=0.05

    for (e, ld) in link_data
        @test fulfills_speedlimit(ld.odesol, track_l)
    end

    # 5 km instance: direct start -> finish link
    track_s = Track(5e3; speedlimit=[40, 30, 13, 30., 40], x_speedlimit=[0, 1e3, 2e3, 3e3, 4e3])
    ports_s = find_ports_flat(track_s, train_l, V, v₀, vf)
    chain_s, _, ld_s = build_link_chain(ports_s, train_l, V, track_s; verbose=false)
    @test chain_s == [1, 5]
    @test ld_s[(1, 5)].value ≈ 0.091373 atol=1e-3
    @test ld_s[(1, 5)].odesol[2, end] ≈ 1.0 atol=0.05
    @test fulfills_speedlimit(ld_s[(1, 5)].odesol, track_s)

    # HoldP_SL -> HoldP_SL, increasing limits (MaxP with η jump at port1.finish)
    t_inc = Track(5e3; speedlimit=[40., 10, 12, 30, 40], x_speedlimit=[0, 1e3, 2e3, 3e3, 4e3])
    ps_inc = find_ports_flat(t_inc, train_l, V, v₀, vf)
    l_inc = link(ps_inc[3], ps_inc[4], train_l, V; ports=ps_inc, k=3)
    @test l_inc.value ≈ 0.01161 atol=1e-3
    @test l_inc.odesol[2, end] ≈ 12.0 atol=0.05
    @test fulfills_speedlimit(l_inc.odesol, t_inc)

    # HoldP_SL -> HoldP_SL, decreasing limits (coast exit inside port1, η ≤ 0 at arrival)
    t_dec = Track(5e3; speedlimit=[40., 14, 12, 30, 40], x_speedlimit=[0, 500.0, 3500, 4000, 4500])
    ps_dec = find_ports_flat(t_dec, train_l, V, v₀, vf)
    l_dec = link(ps_dec[3], ps_dec[4], train_l, V; ports=ps_dec, k=3)
    @test l_dec.value ≈ 1427.6 atol=1.0
    @test l_dec.odesol[2, end] ≈ 12.0 atol=0.05
    @test l_dec.odesol[3, end] ≤ 1e-9
    @test fulfills_speedlimit(l_dec.odesol, t_dec)
end
