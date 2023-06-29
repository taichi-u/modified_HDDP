using Dates
using TOML

export HDDPResults
export load_trjdata_from_toml, load_config_from_toml
export generate_trjdata, save_trjdata_to_toml

"""
Struct of HDDP results.

# Attributes
- `x_all`: State trajectory
- `u_all`: Control on trajectory
- `λ`: Lagrange multiplier
- `p`: Static parameters
- `l_cost_all`: Cost on trajectory
- `ϕ_cost`: Phase cost
- `ψ_constr`: Phase constraint
- `α_all`: Open loop control policy
- `β_all`: Linear closed loop control policy with respect to the state
- `γ_all`: Closed loop control policy with respect to phase constraints
"""
mutable struct HDDPResults
    x_all::Array{Float64,2}
    u_all::Array{Float64,2}
    λ::Array{Float64,1}
    p::Array{Float64,1}
    l_cost_all::Array{Float64,1}
    ϕ_cost::Float64
    ψ_constr::Array{Float64,1}
    α_all::Array{Float64,2}
    β_all::Array{Float64,3}
    γ_all::Array{Float64,3}

    """
    Constructor of HDDPResults.
    """
    function HDDPResults(x_all, u_all, λ, p, l_cost_all, ϕ_cost, ψ_constr, α_all, β_all, γ_all)
        new(x_all, u_all, λ, p, l_cost_all, ϕ_cost, ψ_constr, α_all, β_all, γ_all)
    end
end


""" 
Load trajectory data from TOML file.

# Arguments
- `file_name`: File name of trajectory Data

# Return
- `data`: Trajectory data in Dict{String, Any} format
"""
function load_trjdata_from_toml(file_name)
    return TOML.parsefile(file_name)
end

"""
Load configuration data from TOML file.

# Arguments
- `file_name`: File name of configuration Data

# Return
- `config`: Configuration data in NamedTuple format
"""
function load_config_from_toml(file_name)
    config_dict = TOML.parsefile(file_name)

    # Recursive Conversion from Dict{String,Any} to NamedTuple
    dict2namedtuple(x) = x
    dict2namedtuple(d::Dict) = NamedTuple(Symbol(k) => dict2namedtuple(v) for (k, v) in d)

    return dict2namedtuple(config_dict)
end


"""
Generate trajectory data from the results of HDDP

# Arguments
- `result`: HDDPResults

# Keyword Arguments
- `title`: Title of the TOML file (default value is "HDDP solution: <file_name>")
- `comment`: Comment of the TOML file (default value is "N/A")

# Return
- `data`: Trajectory data
"""
function generate_trjdata(result::HDDPResults; title="HDDP solution: " * file_trjdata, comment="N/A")
    date_now = Dates.now()

    # Data Formatting
    data = Dict(
        "title" => title,
        "datetime" => date_now,
        "comment" => comment,
        "phase" => [Dict(
            "state_node" => result.x_all[:, 1],
            "control_fwd" => [u for u in eachrow(result.u_all)],
            "lagrange_multiplier" => result.λ,
            "static_param" => result.p
        ),]
    )

    # Return data for reoptimization
    return data
end

"""
Save and output the results of HDDP to TOML files.

# Arguments
- `result`: HDDPResults.
- `file_name`: File name of trajectory data.

# Keyword Arguments
- `title`: Title of the TOML file (default value is "HDDP solution: <file_name>")
- `comment`: Comment of the TOML file (default value is "N/A")

# Return
- `data`: Trajectory data
"""
function save_trjdata_to_toml(result::HDDPResults, file_name; title="HDDP solution: " * file_name, comment="N/A")

    data = generate_trjdata(result; title=title, comment=comment)

    # Output to TOML file
    open(file_name, "w") do io
        TOML.print(io, data)
    end

    # Return data for reoptimization
    return data
end