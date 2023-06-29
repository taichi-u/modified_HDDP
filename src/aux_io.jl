"""
Output the results of HDDP to TOML files.

# Arguments
- `file_trjdata`: File name of trajectory Data
- `title`: Title of the TOML file (default value is "HDDP solution: <file_name>")
- `comment`: Comment of the TOML file (default value is "N/A")
"""
function output_toml(file_trjdata, x0, u_all, λ, p; title="HDDP solution: " * file_trjdata, comment="N/A")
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

    # Output to TOML file
    open(file_trjdata, "w") do io
        TOML.print(io, data)
    end

    # Return data for reoptimization
    data
end