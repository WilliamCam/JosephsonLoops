using ModelingToolkit, Symbolics

const Φ₀ = 2.067833848e-15

@independent_variables t
D = Differential(t)
D2 = Differential(t)^2

struct ComponentAPI
    accepted::Vector{Pair{String, Symbol}}
    dev::Vector{Pair{String, Symbol}}
end

@connector Loop begin
    Φ(t), [connect = Flow]
    iₘ(t)
end

@mtkmodel GroundLoop begin
    @components begin
        g = Loop()
    end
    @equations begin
        g.iₘ ~ 0
    end
end

@mtkmodel Branch begin
    @components begin
        in = Loop()
        out = Loop()
    end
    @variables begin
        φ(t)
        i(t)
    end
    @equations begin
        i ~ in.iₘ - out.iₘ
        0 ~ in.Φ + out.Φ
        φ ~ out.Φ
    end
end

@mtkmodel Inductor begin
    @components begin
        in = Loop()
        out = Loop()
    end
    @parameters begin
        βL = 1.0
    end
    @variables begin
        i(t)
    end
    @equations begin
        out.Φ ~  βL*i
        i ~ in.iₘ - out.iₘ 
        0 ~ in.Φ + out.Φ
    end
end

@mtkmodel MutualCoupling begin
    @components begin
        in = Loop()
        out = Loop()
    end

    @parameters begin
        βM = 1.0
    end

    @equations begin

        in.Φ ~ βM * out.iₘ

        out.Φ ~ βM * in.iₘ
    end
end

@mtkmodel ExternalFlux begin
    @components begin
        in = Loop()
        out = Loop()
    end
    @parameters begin
        Φₑ = 1.0
    end
    @equations begin
        -in.Φ ~ Φₑ
        0 ~ in.Φ + out.Φ
    end
end

@mtkmodel Resistor begin
    @extend Branch()
    @parameters begin
        r = 1.0
    end
    @equations begin
        D(φ)~i*r  
    end
end

@mtkmodel Capacitor begin
    @extend Branch()
    @parameters begin
        βc = 1.0
    end
    @equations begin
        D2(φ)~i/βc 
    end
end

@mtkmodel JosephsonJunction begin
    @extend Branch()
    @parameters begin
        βc = 1.0
        r = 1.0
        α = 1.0
    end
    @equations begin

        D2(φ) ~ (i - α*sin(φ) - D(φ)/(r))/(βc)  
    end
end

@mtkmodel CurrentSource begin
    @extend Branch()
    @parameters begin
        I = 1.0
        ω = 1.0, [tunable=true]
    end
    @equations begin
        i ~ I*cos(ω*t)
    end
end

@mtkmodel CurrentSource_twoTone begin
    @extend Branch()
    @parameters begin
        I = 1.0
        ω = 1.0, [tunable=true]

        I₂ = 0.0
        ω₂ = 1.0, [tunable=true]
    end
    @equations begin
        i ~ I*cos(ω*t) + I₂*cos(ω₂*t)
    end
end

@mtkmodel Port begin
    @components begin
        Rₙ = Resistor()
        source = CurrentSource_twoTone()
        in = Loop()
        out = Loop()
    end
    @variables begin
        i(t), [irreducible=true]
        dφ(t), [irreducible=true]
    end
    @equations begin
        [
            connect(source.in, Rₙ.in)
            i ~ source.i - Rₙ.i 
            dφ ~ D(Rₙ.φ)
            connect(Rₙ.out, in)
            connect(source.out, out)
        ]
    end
end
