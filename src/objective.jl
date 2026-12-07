using QuadGK

export compute_objective

function compute_objective(sol::OTCSolution, train::Train, track::Track)
    value, _ = quadgk(x -> begin
        u_x = sol.control(x) 
        (u_x + abs(u_x))/2 + train.ρ * (u_x - abs(u_x))/2 end,
        0, track.length
    )
    value
end