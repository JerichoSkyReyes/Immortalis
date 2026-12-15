"""Approximate flat FLRW background; not an early-universe microphysics solver."""
from math import sqrt, exp, log
from dataclasses import dataclass
MPC=3.085677581491367e22
GYR=1e9*365.25*86400
G=6.67430e-11
C=299792458
@dataclass(frozen=True)
class Cosmology:
    H0_km_s_Mpc: float=67.66
    matter: float=.3111
    radiation: float=9.1e-5
    @property
    def H0(self): return self.H0_km_s_Mpc*1000/MPC
    @property
    def dark_energy(self): return 1-self.matter-self.radiation
    def H(self,a):
        if a<=0: raise ValueError('a must be positive')
        return self.H0*sqrt(self.radiation/a**4+self.matter/a**3+self.dark_energy)
    def age(self,a=1.,n=4096):
        if a<=0 or n<=0 or n%2: raise ValueError('positive a and even positive n required')
        lo=log(a)-35; hi=log(a); dx=(hi-lo)/n
        f=lambda x:1/self.H(exp(x))
        return dx/3*(f(lo)+f(hi)+sum((4 if i%2 else 2)*f(lo+i*dx) for i in range(1,n)))
    def scale_at_age(self,t):
        if t<=0: raise ValueError('positive cosmic age required')
        lo,hi=-80.,0.
        while self.age(exp(hi))<t: hi+=1
        for _ in range(55):
            mid=(lo+hi)/2
            if self.age(exp(mid))<t: lo=mid
            else: hi=mid
        return exp((lo+hi)/2)
if __name__=='__main__':
    u=Cosmology()
    print(f'Age: {u.age()/GYR:.6f} Gyr')
    print(f'Flat density sum: {u.matter+u.radiation+u.dark_energy:.12f}')
    print(f'Critical density: {3*u.H0**2/(8*3.141592653589793*G):.6e} kg/m^3')
