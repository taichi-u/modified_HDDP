function rk4_endpoint(x, T, commands)
    # x = [r; v; m] in km, km/s, kg. T [s] is signed / 逆弧では T < 0。
    function rate(x, F)
        r = x[1:3]
        return [x[4:6]; -132712440041.9393 * r / norm(r)^3 + F / (1000 * x[7]);
                -norm(F) / (9.81 * 2000)]
    end
    h = T / (240 * length(commands))
    for F in commands, _ in 1:240
        k1 = rate(x, F)
        k2 = rate(x + (h / 2) * k1, F)
        k3 = rate(x + (h / 2) * k2, F)
        k4 = rate(x + h * k3, F)
        x += (h / 6) * (k1 + 2k2 + 2k3 + k4)
    end
    return x
end
