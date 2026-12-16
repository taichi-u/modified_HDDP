module PaperOrbitChecks
using Test, ForwardDiff
using HybridDifferentialDynamicProgramming: bracketed_anomaly
include(joinpath(@__DIR__, "../..", "examples", "paper", "orbits.jl"))

@testset "Part 2 (18)–(20), impulse and coast" begin
    r, v = EARTH[1:3], EARTH[4:6]
    dt = 348.79 * DAY * V / (40L)
    rv = kepler(r, v, dt)
    @test kepler(rv[1:3], rv[4:6], -dt) ≈ [r; v] atol = 1e-13
    @test cross(rv[1:3], rv[4:6]) ≈ cross(r, v) atol = 1e-13
    @test impulse(EARTH, [1.,0.,0.], 0., dt)[7] == EARTH[7]
    speed = .001
    z = impulse(EARTH, [1.,0.,0.], speed, dt)
    @test z[7] ≈ exp(-.1 / 19.6133)
    @test z[1:6] ≈ kepler(r, v + [speed,0.,0.], dt)
    @test impulse(EARTH, [1.,0.,0.], speed, dt; at_end = true)[1:6] ≈ rv + [0,0,0,speed,0,0]
    velocity(t) = impulse(EARTH, [1.,0.,0.], t, dt)[1]
    h = 1e-4
    @test ForwardDiff.derivative(velocity, 0.) ≈ (velocity(h) - velocity(-h)) / (2h) atol = 1e-8
    @test ForwardDiff.derivative(t -> ForwardDiff.derivative(velocity, t), 0.) ≈
        (velocity(h) - 2velocity(0.) + velocity(-h)) / h^2 atol = 1e-7
    prob, _ = mars_case(; seed = :zero)
    @test size(only(prob.phases).u) == (3,40)
    @test only(prob.phases).equalities([MARS; 1.], [], [], []) == zeros(6)
    @test last(solve(prob; max_minor_iter = 0)).phases[1].x[7, end] == 1.
end

@testset "Part 2 (21) and (22), circular target and 40/80/160/300 coast arcs" begin
    a = 1.95AU
    @test norm(circular([a,0.,0.,0.,sqrt(MU/a),0.,1.])) < 1e-14
    for (days, N, Tmax, _) in REV_CASES
        dt = days * DAY * V / (N * L)
        x = copy(EARTH)
        for k in 1:N
            x = impulse(x, [1.,0.,0.], 0., dt)
        end
        @test circular(x) ≈ circular(EARTH) atol = 1e-11
        @test x[7] == 1.
        @test x[1:6] ≈ kepler(EARTH[1:3], EARTH[4:6], dt*N) atol = 2e-10
        @test delta_v(EARTH, Tmax, dt) > 0
    end
end

@testset "Part 2 (23),(24), flyby and rendezvous" begin
    body(t) = [t,0.,0.,1.,0.,0.]
    w = [.01,.02,.03,1.5,1.,2.]
    wn = [0.,0.,0.,1.4,2.,3.]
    x = departure(body, w)
    @test x == [1.,0.,0.,1.01,.02,.03,1.5]
    @test encounter(body, x, w, wn) ≈ [-1.,0.,0.,0.,.1]
    @test encounter(body, x, w, wn; final = true) ≈ [-1.,0.,0.,.01,.02,.03]
    @test iszero(encounter(body, departure(body, wn), w, wn))
    @test iszero(encounter(body, departure(body, wn), w, wn; final = true))
    J = ForwardDiff.jacobian(v -> encounter(body, x, v, wn), w)
    @test J[:,6] == [-1.,0.,0.,1.,0.]
end
include(joinpath(@__DIR__, "../..", "examples", "paper", "gtoc4.jl"))

@testset "Tables 5 and 7, 25 GTOC4 boundary evaluations" begin
    # Check implicit differentiation after the bracketed solve / 補正後の陰関数微分
    angle(t) = bracketed_anomaly(t, .91, -.1)
    E = angle(.1)
    slope = inv(1 - .91cos(E) - .1sin(E))
    @test ForwardDiff.derivative(angle, .1) ≈ slope
    @test ForwardDiff.derivative(t -> ForwardDiff.derivative(angle, t), .1) ≈
        -(.91sin(E) - .1cos(E)) * slope^3
    @test_throws DomainError bracketed_anomaly(0., 1., 0.)
    data = gtoc_data()
    rows = gtoc_boundaries(data)
    @test first.(data.elements) == 0:25
    @test first.(data.epochs) == 1:25
    @test length(rows) == 25 && sum(r -> r.constraints, rows) == 126
    @test all(r -> 500 <= r.m0 <= 1500 && r.tf > r.t0 && iszero(r.match_inf), rows)
    @test all(r -> r.propagation_inf < 1e-10 && r.coast_miss_km > 0., rows)
    @test last(rows).tf - first(rows).t0 ≈ 3652.5
    @test all(diff(getproperty.(rows, :m0)) .<= 0.)
    for (i, row) in enumerate(rows)
        body = data.bodies[i + 1]
        x = body(row.tf)
        @test ForwardDiff.derivative(t -> body(t)[1], row.tf) ≈ x[4] * DAY * V / L atol = 1e-12
    end
end
end
