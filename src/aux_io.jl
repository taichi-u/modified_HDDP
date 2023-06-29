using Dates
using TOML

export generate_trjdata, save_trjdata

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
- `file_trjdata`: File name of trajectory Data
- `x_all`: State vectors on trajectory.
- `u_all`: Control input vectors on trajectory.
- `λ`: Lagrange multiplier vectors on trajectory.
- `p`: Static parameters.

# Keyword Arguments
- `title`: Title of the TOML file (default value is "HDDP solution: <file_name>")
- `comment`: Comment of the TOML file (default value is "N/A")
"""
function save_trjdata(file_trjdata, x_all, u_all, λ, p; title="HDDP solution: " * file_trjdata, comment="N/A")

    data = generate_trjdata(x_all[:, 1], u_all, λ, p; title=title, comment=comment)

    # Output to TOML file
    open(file_trjdata, "w") do io
        TOML.print(io, data)
    end

    # Return data for reoptimization
    return data
end