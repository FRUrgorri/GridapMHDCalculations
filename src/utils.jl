#Velocity Profiles
function u_parabolic(b::Real)
    (x,y) -> (9/(4*b^2))*(x^2 - b^2)*(y^2 - 1)
end

"""
  analytical_GeneralHunt_u(l, d_b, grad_p, Ha, n, x)

General Hunt analytical formula (d_b = 0 for Shercliff).

# Arguments
- `l::Float64`: channel aspect ratio.
- `d_b::Float64`: Hartmann walls conductivity ratio.
- `grad_p::Float64`: dimensionless (MHD version) presure gradient.
- `Ha::Float64`: Hartmann number.
- `n::Int`: number of sumands included in Fourier series.
"""
function analytical_Hunt_u(
  # General Hunt analytical formula (d_b = 0 for Shercliff)
  b::Real,          # channel aspect ratio
  cw::Real,        # Hartmann walls conductivity ratio
  grad_p::Real,     # Dimensionless (MHD version) presure gradient
  Ha::Real,         # Hartmann number
  n::Int           # number of sumands included in Fourier series
 )
  
  function V(x::Real,y::Real)
    _V = 0.0
    for k in 0:n
      α_k = (k + 0.5)*π/b
      N = (Ha^2 + 4*α_k^2)^(0.5)
      r1_k = 0.5*( Ha + N) #Typo in the Ni. et al. (2013) paper, it is N not N^2
      r2_k = 0.5*(-Ha + N)

      eplus_1k = 1 + exp(-2*r1_k)
      eminus_1k = 1 - exp(-2*r1_k)
      eplus_2k = 1 + exp(-2*r2_k)
      eminus_2k = 1 - exp(-2*r2_k)
      eplus_k = 1 + exp(-2*(r1_k+r2_k))
    
      e_x_1k = 0.5*(exp(-r1_k*(1-y))+exp(-r1_k*(1+y)))
      e_x_2k = 0.5*(exp(-r2_k*(1-y))+exp(-r2_k*(1+y)))

      V2 = ((cw*r2_k + eminus_2k/eplus_2k)*e_x_1k)/(0.5*N*cw*eplus_1k + eplus_k/eplus_2k)
      V3 = ((cw*r1_k + eminus_1k/eplus_1k)*e_x_2k)/(0.5*N*cw*eplus_2k + eplus_k/eplus_1k)

      _V += 2*(-1)^k*cos(α_k * x)/(b*α_k^3) * (1-V2-V3)
    end
    return _V
  end

  return (x,y) -> V(x,y)*Ha^2*(-grad_p)
end

#Computation of flowrates with grad_p = -1
Q_Hunt(b::Real, cw::Real, Ha::Real, n::Int) = hcubature(x->analytical_Hunt_u(b,cw,-1.0, Ha,n)(x[1],x[2]),[-b,-1.0],[b,1.0])[1]
Q_Shercliff(b::Real, Ha::Real, n::Int) = Q_Hunt(b,0.0,Ha,n)

#Method for normalized  profile with grad_p = 1
function analytical_Hunt_u(b::Real, cw::Real, Ha::Real, n::Int, Q::Real)
  return (x,y)->analytical_Hunt_u(b,cw,-1.0,Ha,n)(x,y)*4*b/Q
end
"""
Shercliff profile as a particular case of the Hunt profiles (cw = 0)
"""
Shercliff_u(b::Real, grad_p::Real, Ha::Real, n::Int) = analytical_Hunt_u(b, 0.0, grad_p, Ha, n)

#Method for normalized  profile to have Umean = 1.0
Shercliff_u(b::Real, Ha::Real, n::Int,Q::Real) = analytical_Hunt_u(b, 0.0, Ha, n,Q::Real)

"""
Analitical formulas for pressure drop gradients (:mhd discretization of the pressure field)
"""

kp_shercliff_cartesian(b::Real,Ha::Real)= 1/(Ha*(1-0.852*Ha^(-0.5)/b-1/Ha))
kp_shercliff_cylinder(Ha::Real) = (3/8)*pi/(Ha-(3/2)*pi)
kp_hunt(b::Real,Ha::Real) = 1/(Ha*(1-0.956*Ha^(-0.5)/b-1/Ha))
kp_glukhih(Ha::Real,cw::Real) = (3/8)*pi*(1+0.833*cw*Ha-0.019*(cw*Ha)^2)/Ha

function kp_tillac(b::Real,Ha::Real,cw_s::Real,cw_Ha::Real)
  k_s = (1/(3*b))*(Ha^(0.5)/(1+cw_s*Ha^(0.5)))
  k_Ha = (1+cw_Ha)/(1/Ha + cw_Ha)
  return 1/(k_s+k_Ha)
end
 

# Model information utilities
get_model(Ω) = Ω.model

get_tag_names(model::DiscreteModel) = get_face_labeling(model).tag_to_name  
get_tag_names(model::GridapDistributed.DistributedDiscreteModel) = typeof(local_views(model))<:DebugArray ? get_tag_names(local_views(model).items[1]) : get_tag_names(local_views(model).item)
get_tag_names(mounted_model::mounted_models) = mounted_model.BCs.tags.tags_J  

get_tag_domain_names(mounted_model::mounted_models) =  mounted_model.BCs.tags.tags_domain


