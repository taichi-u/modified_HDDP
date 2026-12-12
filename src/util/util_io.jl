using Dates
using TOML

export load_trjdata_from_toml, load_config_from_toml
export generate_trjdata, save_trjdata_to_toml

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

    return dict2namedtuple(config_dict)
end

dict2namedtuple(x) = x
dict2namedtuple(d::Dict) = NamedTuple(Symbol(k) => dict2namedtuple(v) for (k, v) in d)

"""
Generate trajectory data from the results of HDDP

# Arguments
- `results`: Trajectory

# Keyword Arguments
- `title`: Title of the TOML file (default value is "HDDP solution")
- `comment`: Comment of the TOML file (default value is "N/A")

# Return
- `data`: Trajectory data
"""
function generate_trjdata(results::Trajectory; title="HDDP solution", comment="N/A")
    date_now = Dates.now()

    # Data Formatting
    data = Dict(
        "title" => title,
        "datetime" => date_now,
        "comment" => comment,
        "phase" => [Dict(
            "state_node" => results.x_all[:, 1],
            "control_fwd" => [u for u in eachrow(results.u_all)],
            "lagrange_multiplier" => results.λ,
            "static_param" => results.p
        ),]
    )

    # Return data for reoptimization
    return data
end

"""
Save and output the results of HDDP to TOML files.

# Arguments
- `results`: Trajectory.
- `file_name`: File name of trajectory data.

# Keyword Arguments
- `title`: Title of the TOML file (default value is "HDDP solution: <file_name>")
- `comment`: Comment of the TOML file (default value is "N/A")

# Return
- `data`: Trajectory data
"""
function save_trjdata_to_toml(results::Trajectory, file_name; title="HDDP solution: " * file_name, comment="N/A", include_policy=true)

    data = generate_trjdata(results; title=title, comment=comment)

    if include_policy && !isnothing(results.policy)
        data["policy"] = policy_data(results.policy)
    end

    # Output to TOML file
    open(file_name, "w") do io
        TOML.print(io, data)
    end

    # Return data for reoptimization
    return data
end
