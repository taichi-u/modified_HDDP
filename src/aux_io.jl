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

    # Recursive Conversion from Dict{String,Any} to NamedTuple
    dict2namedtuple(x) = x
    dict2namedtuple(d::Dict) = NamedTuple(Symbol(k) => dict2namedtuple(v) for (k, v) in d)

    return dict2namedtuple(config_dict)
end


"""
Generate trajectory data from the results of HDDP

# Arguments
- `x0`: Initial state vector.
- `u_all`: Control input vectors on trajectory.
- `λ`: Lagrange multiplier vectors on trajectory.
- `p`: Static parameters.

# Keyword Arguments
- `title`: Title of the TOML file (default value is "HDDP solution: <file_name>")
- `comment`: Comment of the TOML file (default value is "N/A")

# Return
- `data`: Trajectory data
"""
function generate_trjdata(x0, u_all, λ, p; title="HDDP solution: " * file_trjdata, comment="N/A")
    date_now = Dates.now()

    # Data Formatting
    data = Dict(
        "title" => title,
        "datetime" => date_now,
        "comment" => comment,
        "phase" => [Dict(
            "state_node" => x0,
            "control_fwd" => [u for u in eachrow(u_all)],
            "lagrange_multiplier" => λ,
            "static_param" => p
        ),]
    )

    # Return data for reoptimization
    return data
end

"""
Save and output the results of HDDP to TOML files.

# Arguments
- `file_name`: File name of trajectory Data
- `x_all`: State vectors on trajectory.
- `u_all`: Control input vectors on trajectory.
- `λ`: Lagrange multiplier vectors on trajectory.
- `p`: Static parameters.

# Keyword Arguments
- `title`: Title of the TOML file (default value is "HDDP solution: <file_name>")
- `comment`: Comment of the TOML file (default value is "N/A")

# Return
- `data`: Trajectory data
"""
function save_trjdata_to_toml(file_name, x_all, u_all, λ, p; title="HDDP solution: " * file_name, comment="N/A")

    data = generate_trjdata(x_all[:, 1], u_all, λ, p; title=title, comment=comment)

    # Output to TOML file
    open(file_name, "w") do io
        TOML.print(io, data)
    end

    # Return data for reoptimization
    return data
end