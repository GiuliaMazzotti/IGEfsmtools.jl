abstract type AbstractCorrection{Tf <: Real} end

abstract type AbstractPrecip{Tf} <: AbstractCorrection{Tf} end

Base.@kwdef struct LinearPrecip{Tf} <: AbstractPrecip{Tf}
    mult::Tf = 0
    cst::Tf = 1
end

Base.@kwdef struct MaxBiasPrecip{Tf} <: AbstractPrecip{Tf}
    mult::Tf = 1
end

Base.@kwdef struct YearMaxBiasPrecip{Tf} <: AbstractPrecip{Tf}
    mult::Tf = 1
end

Base.@kwdef struct YearMaxElevBiasPrecip{Tf} <: AbstractPrecip{Tf}
    mult1::Tf = 0.95
    mult2::Tf = 1
    mult3::Tf = 1.05
    elev1::Tf = 1000
    elev2::Tf = 2000
end

Base.@kwdef struct YearMaxDateBiasPrecip{Tf} <: AbstractPrecip{Tf}
    mult::Tf = 1
end

Base.@kwdef struct YearMaxDateElevBiasPrecip{Tf} <: AbstractPrecip{Tf}
    mult::Tf = 1
    elev1::Tf = 1000
    elev2::Tf = 2000
end

function list_to_table(list, factor::Symbol)
    ids = sort(unique(list.id))
    yrs = sort(unique(list.year))
    factors  = Dict((r.year, r.id) => r[factor] for r in eachrow(list))
    table   = [get(factors, (y, id), 1.0) for id in ids, y in yrs]                 # stations × années, défaut = 1
    return (data = table, ids = ids, years = yrs)
end


@inline precip_cor(c::LinearPrecip{Tf}, elevation) where {Tf} = Tf.(elevation) .* c.mult .+ c.cst

@inline precip_cor(c::MaxBiasPrecip{Tf}, bias_list) where {Tf} = Tf.(bias_list) .* c.mult

@inline precip_cor(c::YearMaxBiasPrecip{Tf}, bias_list) where {Tf} = Tf.(list_to_table(bias_list, :factor_own).data) .* c.mult

@inline precip_cor(c::YearMaxElevBiasPrecip{Tf}, (bias_list, elevation)) where {Tf} = Tf.(list_to_table(bias_list, :factor_own).data) .* ifelse.(elevation .< c.elev1, c.mult1, ifelse.(elevation .> c.elev2, c.mult3, c.mult2))

@inline precip_cor(c::YearMaxDateBiasPrecip{Tf}, bias_list) where {Tf} = Tf.(list_to_table(bias_list, :factor_date).data) .* c.mult

@inline precip_cor(c::YearMaxDateElevBiasPrecip{Tf}, (bias_list, elevation)) where {Tf} = Tf.(list_to_table(bias_list, :factor_own).data) .* ifelse.(elevation .< c.elev1, c.mult1, ifelse.(elevation .> c.elev2, c.mult3, c.mult2))


build_precip(::Type{T}, Tf) where {T} = T{Tf}()                        # bare type: defaults
build_precip(s::SchemeSpec{T}, Tf) where {T} = T{Tf}(; s.kwargs...)    # spec: your parameters