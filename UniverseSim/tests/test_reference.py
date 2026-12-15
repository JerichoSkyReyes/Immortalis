"""Independent analytic limits and I/O tests, no external binary required."""
from pathlib import Path
from tempfile import TemporaryDirectory
import struct
import unittest
try:
    import numpy as np
    import scipy
except ImportError:
    np=None
else:
    from validation.linear_gas import solution,A0,A1
    from validation.spectral import reference
    from validation.ramses.interface import prepare,records
    from validation.ramses.cases import case,targets
    from validation.measure import spectrum,stack_spectra,compare,primitive_array
    from validation.qualification import conserved
    from immortalis.gas import primitive


@unittest.skipIf(np is None,"Simulation dependencies optional")
class ReferenceTests(unittest.TestCase):
    def test_linear_exact_growing_mode(self):
        a=np.geomspace(A0,A1,21)
        result=solution(a,1.,.16,0.,[1.,1.,1.,1.])
        np.testing.assert_allclose(result,np.tile((a/A0)[:,None],(1,4)),rtol=1e-11,atol=0)

    def test_exact_compensated_mode(self):
        a=np.geomspace(A0,A1,21)
        initial=[-.2,0.,.8,0.]
        result=solution(a,.31,.20,0.,initial)
        np.testing.assert_allclose(result,np.tile(initial,(len(a),1)),atol=1.e-13)

    def test_pressure_only_response(self):
        # For test baryons in an EdS background with no cold mode and
        # fb=0, the linear equation is a free oscillator in tau.
        from validation.linear_gas import K,H0
        a=np.geomspace(A0,A1,17)
        cs=6500.
        num=solution(a,1.,0.,cs,[0.,0.,1.,0.])
        tau=2*(1/np.sqrt(A0)-1/np.sqrt(a))
        np.testing.assert_allclose(num[:,2],np.cos(K*cs*A0/H0*tau),rtol=2.e-12)

    def test_independent_nonlinear_reference(self):
        a,info=reference(96)
        b,other=reference(192)
        np.testing.assert_allclose(a,b,atol=1e-9,rtol=0)
        self.assertGreater(other["min_density"],.7)
        self.assertLess(info["tail"],1.e-8)
        self.assertGreater(abs(a[-1,1,1]-a[0,1,1]),1.e-3)
        np.testing.assert_allclose(a[0,:2,1:],0.,atol=1e-14)

    def test_grafic_orientation_and_units(self):
        state=case("pilot",8)
        pos,v,g,mesh,bg,a0,a1=state
        with TemporaryDirectory() as tmp:
            root=Path(tmp)/"case"
            prepare(root,state,targets(a0,a1))
            with self.assertRaises(FileExistsError):
                prepare(root,state,targets(a0,a1))
            def cube(name):
                data=list(records(root/"ic"/("ic_"+name)))
                header=struct.unpack("<3i8f",data[0])
                self.assertEqual(header[:3],(8,8,8))
                self.assertEqual(header[3],20.)
                return np.stack([np.frombuffer(plane,"<f4").reshape(8,8) for plane in data[1:]]).T
            d,u,p=primitive(g)
            np.testing.assert_allclose(cube("deltab"),d-1,atol=1.e-8)
            h=bg.params.H0
            for axis,tag in enumerate("xyz"):
                np.testing.assert_allclose(cube("velb"+tag),u[axis]*h/a0,rtol=1.e-7,atol=1e-8)
                np.testing.assert_allclose(cube("velc"+tag),v[axis].reshape(d.shape),rtol=1.e-7,atol=1e-8)
                base=np.indices(d.shape)[axis]*20.
                delta=(pos[axis].reshape(d.shape)-base+80.)%160-80.
                np.testing.assert_allclose(cube("posc"+tag),delta*h/100,atol=1.e-6)
            kelvin=(1+cube("tempb").astype(float))*1.356e-2/a0**2
            recovered=kelvin*1.380649e-16/1.6605390e-24/1.e10*(a0/h)**2*d
            np.testing.assert_allclose(recovered,p,rtol=1.e-7)

    def test_broken_record(self):
        with TemporaryDirectory() as tmp:
            f=Path(tmp)/"file"
            for data in (b"x",struct.pack("<ii",8,4),struct.pack("<iii",4,9,2)):
                f.write_bytes(data)
                with self.assertRaises(ValueError):
                    list(records(f))

    def test_mismatched_background_refused(self):
        from immortalis.cosmology import Background
        st=list(case("pilot",8))
        st[4]=Background()
        with TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError):
                prepare(Path(tmp)/"case",st,targets(st[5],st[6]))

    def test_spectral_comparison_retains_phase(self):
        x,v,g,mesh,bg,a0,a1=case("pilot",8)
        ref=spectrum(x,v*a0/bg.params.H0,primitive_array(g),mesh.length)
        shift=primitive_array(np.roll(g,1,1))
        alt=spectrum(x,v*a0/bg.params.H0,shift,mesh.length)
        np.testing.assert_allclose(abs(ref["gas"]),abs(alt["gas"]),atol=1e-14)
        diff=compare(stack_spectra([alt]),stack_spectra([ref]))
        self.assertGreater(diff["gas"],.1)
        self.assertEqual(diff["cold"],0.)
        alt["k"]=alt["k"][:,::-1]
        with self.assertRaises(ValueError):
            compare(stack_spectra([alt]),stack_spectra([ref]))

    def test_safety_checks_fail_closed(self):
        diag=dict(mass=0.,bulk=0.,cfl=.4,motion=.2,min_density=1.,min_pressure=1.)
        self.assertTrue(conserved(diag))
        for key,value in (("mass",float("nan")),("cfl",.4501),("motion",.5),
                          ("bulk",1.e-6),("min_pressure",0.),("global_retries",1)):
            self.assertFalse(conserved({**diag,key:value}))
