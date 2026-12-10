"""Steady exterior of a sphere. Length is in radii and velocity in far-field slip units."""
module WildSphere
using LinearAlgebra, SparseArrays, TOML
BLAS.set_num_threads(1)

radial(n, outer, scale) = 1 .+ scale .* expm1.(range(0, log1p((outer-1)/scale), length=n+1))

function derivative(x, y, i)
    # Derivative of the quadratic interpolant on the three closest ordered nodes.
    k = clamp(i-1, 1, length(x)-2)
    a,b,c = x[k:k+2]
    t = x[i]
    (2t-b-c)/((a-b)*(a-c))*y[k] + (2t-a-c)/((b-a)*(b-c))*y[k+1] +
        (2t-a-b)/((c-a)*(c-b))*y[k+2]
end

# Positive neighbouring weights for A f'' + B f', with exponential fitting in advection-dominated cells.
function weights(a,b,hm,hp)
    z = abs(b)*max(hm,hp)/(2a)
    effective = z < 1e-6 ? a*(1+z^2/3) : a*z/tanh(z)
    ((2effective/hm-b)/(hp+hm), (2effective/hp+b)/(hp+hm))
end

function drift_slope(a,b,hm,hp,left,centre,right)
    h=max(hm,hp)
    z=abs(b)*h/(2a)
    v=z<1.e-3 ? 2z/3-4z^3/45 : (z>24 ? 1. : 1/tanh(z)-z/sinh(z)^2)
    de=sign(b)*h/2*v
    ((2de/hm-1)*(centre-left)+(2de/hp+1)*(centre-right))/(hp+hm)
end

function flow_rates(r,mu,q)
    nr,nt = size(q)
    qr = [derivative(r,view(q,:,j),i) for i=1:nr,j=1:nt]
    qm = [derivative(mu,view(q,i,:),j) for i=1:nr,j=1:nt]
    radial_per_gap = zeros(nr,nt)
    polar = similar(qr)
    for j=1:nt, i=1:nr
        m = mu[j]
        if i==1
            radial_per_gap[i,j] = 2m*qr[i,j]-(1-m^2)*derivative(mu,view(qr,1,:),j)
        else
            radial_per_gap[i,j] = (2m*q[i,j]-(1-m^2)*qm[i,j])/(r[i]-1)
        end
        polar[i,j] = 2q[i,j]+r[i]*qr[i,j]
    end
    (;qr,radial_per_gap,polar)
end

function external_flow(r,mu,target_re,friction,mode)
    nr,nt = length(r),length(mu)
    count = nr*nt
    q = [0.5*(1-x^-3) for x in r, m in mu]
    if mode in ("potential","diffusion")
        q .*= mode=="diffusion" ? 0. : 1.
        return q, 0, 0., 0.
    end
    farq = mode=="creeping" ? 0.5*(1-inv(r[end])) : q[end,1]
    farv = mode=="creeping" ? -r[end]^-3 : 0.
    # q=psi/(r² sin² theta), vorticity variable = omega_phi/(r sin theta).
    # -Delta_5 q = vorticity,  Delta_5 vorticity - Re_R u.grad(vorticity)=0.
    err=Inf
    eta=zeros(nr,nt)
    nstage=ceil(Int,target_re/(friction==0 ? 48. : 22.))
    total=0
    # Reynolds-number continuation keeps Newton on the steady branch connected
    # to the Stokes solution. All discontinuous or failed stages are rejected.
    for stage=0:nstage
      re=nstage==0 ? 0. : target_re*stage/nstage
      converged=false
      for iteration=1:95
        total+=1
        newton=re!=0
        rates=flow_rates(r,mu,q)
        rows=Int[]; cols=Int[]; vals=Float64[]
        rhs=zeros(2count)
        put(i,j,v)=(push!(rows,i);push!(cols,j);push!(vals,v))
        for j=1:nt, i=1:nr
            k=i+(j-1)*nr
            x,m=r[i],mu[j]
            if i==1
                put(k,k,1.)
                # u_theta=b*tau_rtheta/mu at a spherical surface. b/R=infinity is stress-free.
                w=2+friction
                h=r[2]-1; l=r[3]-1
                put(count+k,count+k,1.)
                put(count+k,k,-w*(h+l)/(h*l))
                put(count+k,k+1,w*l/(h*(l-h)))
                put(count+k,k+2,-w*h/(l*(l-h)))
            elseif i==nr
                put(k,k,1.);rhs[k]=farq
                put(count+k,count+k,1.);rhs[count+k]=farv
            else
                for offset in (0,count)
                    adv = offset==0 ? 0. : re
                    br=4/x-adv*(x-1)*rates.radial_per_gap[i,j]
                    bm=-4m/x^2-adv*(1-m^2)*rates.polar[i,j]/x
                    wm,wp=weights(1.,br,x-r[i-1],r[i+1]-x)
                    k0=k+offset
                    put(k0,k0-1,-wm);put(k0,k0+1,-wp)
                    diag=wm+wp
                    if j==1 || j==nt
                        jp=j==1 ? j+1 : j-1
                        ax=bm/(mu[jp]-m)
                        put(k0,k0+(jp-j)*nr,-ax)
                        diag+=ax
                    else
                        am,ap=weights((1-m^2)/x^2,bm,m-mu[j-1],mu[j+1]-m)
                        put(k0,k0-nr,-am);put(k0,k0+nr,-ap)
                        diag+=am+ap
                    end
                    put(k0,k0,diag)
                    offset==0 && put(k0,count+k,-1.)
                    if newton && offset==count
                        # Differentiate the fitted vorticity fluxes in the local
                        # streamfunction; this is the Newton Jacobian of the same equations.
                        hm=x-r[i-1];hp=r[i+1]-x
                        db=drift_slope(1.,br,hm,hp,eta[i-1,j],eta[i,j],eta[i+1,j])
                        if j==1 || j==nt
                            dc=0. # polar drift perturbation vanishes on either axis
                        else
                            dm=mu[j+1]-m
                            dc=drift_slope((1-m^2)/x^2,bm,dm,dm,eta[i,j-1],eta[i,j],eta[i,j+1])
                            w=re*(1-m^2)*db/(2dm)
                            put(k0,k-nr,-w);put(k0,k+nr,w)
                            rhs[k0]+=w*(q[i,j+1]-q[i,j-1])
                        end
                        p=-re*(1-m^2)*dc
                        wl=-p*hp/(hm*(hm+hp)); wr=p*hm/(hp*(hm+hp))
                        wc=-2re*m*db+2p/x+p*(hp-hm)/(hm*hp)
                        put(k0,k-1,wl);put(k0,k+1,wr);put(k0,k,wc)
                        rhs[k0]+=wl*q[i-1,j]+wr*q[i+1,j]+wc*q[i,j]
                    end
                end
            end
        end
        sol=sparse(rows,cols,vals,2count,2count)\rhs
        trial=reshape(sol[1:count],nr,nt)
        vort=reshape(sol[count+1:end],nr,nt)
        err=max(maximum(abs.(trial-q)),maximum(abs.(vort-eta))/max(1.,maximum(abs.(vort))))
        relax = re==0 ? 1.0 : err<.5 ? 1. : min(.65,.8/err)
        get(ENV,"WILD_FLOW_TRACE","")=="1" && iteration%25==0 && println("flow iteration ",iteration," update ",err)
        q .+= relax.*(trial.-q)
        eta .+= relax.*(vort.-eta)
        if err<3e-8
            converged=true
            break
        end
      end
      converged || error("Unconverged external flow at Re_R=$re, last update $err")
    end
    check=mode=="creeping" ? maximum(abs(q[i,j]-.5*(1-1/r[i])) for i=1:nr,j=1:nt) : 0.
    return q,total,err,check
end

function interpolate_q(x,m,r,mu,q,qr)
    i=clamp(searchsortedlast(r,x),1,length(r)-1)
    j=clamp(searchsortedlast(mu,m),1,length(mu)-1)
    dx=r[i+1]-r[i]; a=(x-r[i])/dx; b=(m-mu[j])/(mu[j+1]-mu[j])
    value=0.
    for (jj,w) in ((j,1-b),(j+1,b))
        value+=w*((1+2a)*(1-a)^2*q[i,jj]+a*(1-a)^2*dx*qr[i,jj]+
            a^2*(3-2a)*q[i+1,jj]+a^2*(a-1)*dx*qr[i+1,jj])
    end
    value
end

function face_coefficients(volume_flux,conductance)
    pe=volume_flux/conductance
    abs(pe)<1e-6 && return (conductance*(1+pe/2+pe^2/12),conductance*(1-pe/2+pe^2/12))
    pe>50 && return (volume_flux,0.)
    pe< -50 && return (0.,-volume_flux)
    right=volume_flux/expm1(pe)
    right+volume_flux,right
end

function scalar(r,mu,q,rates,kappa,nr,nt)
    rf=radial(nr,r[end],.002)
    mf=collect(range(-1.,1.,length=nt+1))
    rc=(rf[1:end-1]+rf[2:end])/2
    # Fluxes of the streamfunction cancel on every closed finite volume.
    psi=[x^2*(1-m^2)*interpolate_q(x,m,r,mu,q,rates.qr) for x in rf,m in mf]
    dm=2/nt
    rows=Int[];cols=Int[];vals=Float64[]
    put(i,j,v)=(push!(rows,i);push!(cols,j);push!(vals,v))
    rhs=zeros(nr*nt); outlet=zeros(nt); gas=zeros(nt)
    for j=1:nt, i=1:nr+1
        lo=i>1 ? rc[i-1] : 1.
        hi=i<=nr ? rc[i] : rf[end]
        f,g=face_coefficients(psi[i,j]-psi[i,j+1],kappa*dm/(1/lo-1/hi))
        k=i+(j-1)*nr
        if i<=nr
            put(k,k,g)
            if i==1
                rhs[k]+=f;gas[j]=g
            else
                put(k,k-1,-f)
            end
        end
        if i>1
            put(k-1,k-1,f)
            if i<=nr
                put(k-1,k,-g)
            else
                outlet[j]=f
            end
        end
    end
    for j=2:nt,i=1:nr
        f,g=face_coefficients(psi[i+1,j]-psi[i,j],kappa*(1-mf[j]^2)*(rf[i+1]-rf[i])/dm)
        k=i+(j-2)*nr
        put(k,k,f);put(k,k+nr,-g);put(k+nr,k,-f);put(k+nr,k+nr,g)
    end
    c=reshape(sparse(rows,cols,vals,nr*nt,nr*nt)\rhs,nr,nt)
    inlet=sum(gas.*(1 .- c[1,:]))
    exit_rate=sum(outlet.*c[end,:])
    (;sh=inlet/kappa, balance=abs(inlet-exit_rate)/inlet, bounds=collect(extrema(c)))
end

function main(args)
    folder, mode = args[1:2]
    re, kappa, friction, outer = parse.(Float64,args[3:6])
    n, m, ns, ms = parse.(Int,args[7:10])
    mkpath(folder)
    r=radial(n,outer,.10); mu=collect(range(-1.,1.,length=m+1))
    q,iterations,residual,creeping=external_flow(r,mu,re,friction,mode)
    rates=flow_rates(r,mu,q)
    approx=scalar(r,mu,q,rates,kappa,ns,ms)
    open(joinpath(folder,"velocity.bin"),"w") do f
        write(f,Int32(length(r)),Int32(length(mu)),r,mu,rates.radial_per_gap,rates.polar)
    end
    rec=Dict("mode"=>mode,"re_radius"=>re,"diffusivity_radius_units"=>kappa,"inverse_slip_length"=>friction,
        "outer_radius"=>outer,"flow_cells"=>[n,m],"scalar_cells"=>[ns,ms],"iterations"=>iterations,
        "flow_residual"=>residual,"creeping_q_max_error"=>creeping,"surface_equatorial_speed_over_slip"=>rates.polar[1,(m÷2)+1],
        "finite_volume_sherwood_d"=>approx.sh,"relative_oxygen_budget_error"=>approx.balance,"concentration_bounds"=>approx.bounds)
    open(f->TOML.print(f,rec),joinpath(folder,"steady.toml"),"w")
    println(folder,"  Sh=",approx.sh,"  budget=",approx.balance,"  flow iterations=",iterations)
end
end
if abspath(PROGRAM_FILE)==@__FILE__
    WildSphere.main(ARGS)
end
