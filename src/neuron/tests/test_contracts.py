"""Unit/coverage contracts independent of the nonlinear simulator."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from field_adapter import trajectory_positions,geometry_hash,load_transfer
from stimulation import Pulse,point_source_basis,combine_basis,combine_cases
from simulation import propagated


class Contracts(unittest.TestCase):
    def test_point_source_units(self):
        # 1 A, 1 metre away, sigma=1 S/m -> 1/(4pi) volts.
        phi=point_source_basis([[1e6,0,0]],[[0,0,0]],1)
        self.assertAlmostEqual(phi[0,0],1/(4*np.pi))
        # 2 mA * V/A -> 2 * phi mV at the NEURON boundary.
        self.assertAlmostEqual(phi[0,0]*2,1/(2*np.pi))

    def test_montage_rejects_unbalanced_nan(self):
        for phi,w in (([[1],[2]],[1,0]),([[np.nan],[2]],[-1,1])):
            with self.assertRaises(ValueError):combine_basis(phi,w)

    def test_biphasic_charge(self):
        for gap in (0,.02):
            t,w=Pulse(width_ms=.3,gap_ms=gap).vectors(10)
            self.assertAlmostEqual(float(np.trapezoid(w,t)),0.,places=12)

    def test_polyline_arclength(self):
        xyz=trajectory_positions([[0,0,0],[1,0,0],[1,2,0]],[500,1500,3000])
        np.testing.assert_allclose(xyz,[[.5,0,0],[1,.5,0],[1,2,0]])
        with self.assertRaises(ValueError):trajectory_positions([[0,0,0],[1,0,0]],[1001])

    def test_contact_identity_and_geometry(self):
        s=np.array([0.,1.]);xyz=np.zeros((2,3))
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'field.npz'
            np.savez(p,s_um=s,xyz_mm=xyz,geometry_hash=geometry_hash('c',s,xyz),
                     units_coords='mm',units_phi='V/A',contact_ids=[3,7],phi_V_A=[[1,2],[4,8]],metadata_json='{}')
            transfer,_=load_transfer(p,'c',s,xyz,{3:-1,7:1})
            np.testing.assert_allclose(transfer,[3,6])
            with self.assertRaises(ValueError):load_transfer(p,'c',s,xyz,{1:-1,7:1})
            with self.assertRaises(ValueError):load_transfer(p,'c',s,xyz+1,{3:-1,7:1})

    def test_case_solution_takes_only_montages_it_solved(self):
        s=np.array([0.,1.]);xyz=np.zeros((2,3))
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'field.npz'
            # Two leads, one bipole case each (solver ids 3/5 and 11/13).
            np.savez(p,s_um=s,xyz_mm=xyz,geometry_hash=geometry_hash('c',s,xyz),units_coords='mm',
                     units_phi='V/A',contact_ids=[3,5,11,13],phi_V_A=[[1,2],[10,20]],
                     basis=[[1,-1,0,0],[0,0,1,-1]],case_names=['lead1_3+5-','lead2_3+5-'],metadata_json='{}')
            for w,want in (({3:1,5:-1},[1,2]),({11:1,13:-1},[10,20]),({3:1,5:-1,11:1,13:-1},[11,22]),
                           ({3:-2,5:2},[-2,-4])):
                np.testing.assert_allclose(load_transfer(p,'c',s,xyz,w)[0],want)
            for w in ({3:1,11:-1},{3:1,5:-1,11:1},{4:1,5:-1}):
                with self.assertRaises(ValueError):load_transfer(p,'c',s,xyz,w)
        with self.assertRaises(ValueError):combine_cases([[1.]],[[1,-1]],[1,0])

    def test_montages_take_sides_from_the_geometry(self):
        from recruitment import montages,bipole_centre,MIDLINE_X
        at=lambda x,z:np.array([x,80.,z])
        # Lead 1 is the RIGHT one here: names follow x, not the lead number.
        centers={(1,3):(3,at(MIDLINE_X-1.5,132.)),(1,5):(5,at(MIDLINE_X-1.5,140.)),
                 (2,3):(11,at(MIDLINE_X+1.5,132.)),(2,5):(13,at(MIDLINE_X+1.5,140.))}
        m=montages(centers,3,5)
        self.assertEqual({k:v['leads'] for k,v in m.items()},{'l':[2],'r':[1],'lr':[1,2]})
        self.assertEqual(m['lr']['weights'],{3:1.,5:-1.,11:1.,13:-1.})
        np.testing.assert_allclose(bipole_centre(centers,3,5),[MIDLINE_X,80,136])
        one={k:v for k,v in centers.items() if k[0]==1}
        self.assertEqual(montages(one,3,5),{'single':dict(leads=[1],weights={3:1.,5:-1.})})
        same={k:(v[0],v[1]-[3,0,0]) if k[0]==2 else v for k,v in centers.items()}
        with self.assertRaises(ValueError):montages(same,3,5)
        with self.assertRaises(ValueError):montages(centers,3,6)
        with self.assertRaises(ValueError):montages(centers,3,5,{'x':[3]})

    def test_report_union_takes_each_program_at_its_own_threshold(self):
        import recruitment as R
        geos=[dict(name='%s__abeta10__base'%f,fibre=f,variant='base',tract='dc',kind='abeta',
                   diameter_um=10.,side=f.split('_')[1]) for f in ('dc_left_00','dc_right_00')]
        mont={'l':dict(leads=[1],weights={'3':1,'5':-1}),'r':dict(leads=[2],weights={'11':1,'13':-1}),
              'lr':dict(leads=[1,2],weights={'3':1,'5':-1,'11':1,'13':-1})}
        cases=[dict(name='%s__%s__panel'%(m,g['name']),montage=m,geometry=g['name'],protocol='panel',dt_ms=.005)
               for m in mont for g in geos]
        cases.append(dict(cases[0],name=cases[0]['name']+'__dt2',dt_ms=.0025))
        th={'l':(2.,8.),'r':(4.,3.),'lr':(1.5,2.5)}          # (left fibre, right fibre), mA
        p=dict(run_dir='x',solution='x/solution_bg.npz',contacts=[3,5],montages=mont,amplitude='per lead',
               protocols=dict(panel=dict(what='test')),report=dict(ceiling_mA=3.5,dura_factor=1.4),checks=[],
               max_mA=100.,dt_ms=.005,geometries=geos,cases=cases)
        res={c['name']:dict(name=c['name'],status='bracketed',
                            threshold_mA=th[c['montage']][0 if 'left' in c['geometry'] else 1]) for c in cases}
        res[cases[-1]['name']]['threshold_mA']=2.02
        table=R.tabulate(p,res)
        union=table['l|r','panel','dc','abeta',10.]
        self.assertEqual({f:v['th'] for f,v in union.items()},{'dc_left_00':2.,'dc_right_00':3.})
        pt=R.perception(table)
        self.assertEqual((pt['l','panel'],pt['r','panel'],pt['lr','panel']),(2.,3.,1.5))
        hit=lambda m,f,**k:R.recruited(table[m,'panel','dc','abeta',10.][f],'panel',**k)
        # The left fibre: l needs 2 <= 1.4*2; r needs 4 <= 1.4*3 = 4.2, so r alone recruits it too.
        self.assertTrue(hit('l','dc_left_00',pt=pt,factor=1.4))
        self.assertTrue(hit('r','dc_left_00',pt=pt,factor=1.4))
        self.assertFalse(hit('l','dc_right_00',pt=pt,factor=1.4))
        self.assertTrue(hit('l|r','dc_right_00',pt=pt,factor=1.4))
        self.assertFalse(hit('l','dc_right_00',mA=3.5))
        self.assertTrue(hit('l|r','dc_right_00',mA=3.5))
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp);(out/'results').mkdir()
            (out/'plan.json').write_text(json.dumps(p))
            for r in res.values():(out/'results'/(r['name']+'.json')).write_text(json.dumps(r))
            class A:pass
            a=A();a.out=str(out)
            R.report(a)
            rep=json.loads((out/'report.json').read_text())
            self.assertEqual([g['montage'] for g in rep['groups']],['l','r','lr','l|r'])
            self.assertEqual(rep['groups'][3]['at_dura'],{'left':1,'right':1})
            self.assertEqual(rep['groups'][0]['within_ceiling'],{'left':1,'right':0})
            self.assertAlmostEqual(rep['checks'][0]['change'],.01)
            self.assertTrue((out/'recruitment.png').exists())

    def test_simultaneous_excursions_are_not_propagation(self):
        t=np.arange(10.)
        v=np.full((9,10),-60.);v[:,5:7]=20
        self.assertFalse(propagated(t,v,np.arange(9.),0)[0])
        v[7,:]=-60;v[7,6:8]=20
        self.assertTrue(propagated(t,v,np.arange(9.),0)[0])

    def test_default_pulse_unchanged(self):
        t,w=Pulse().vectors(20)
        np.testing.assert_allclose(t,[0,5,5,5.3,5.3,5.32,5.32,5.62,5.62,20])
        np.testing.assert_array_equal(w,[0,0,1,1,0,0,-1,-1,0,0])

    def test_rado_train(self):
        # Khadka 2020: 3 pulses at 50 Hz, 300 us, 6 ms passive discharge.
        p=Pulse(width_ms=.3,gap_ms=0,count=3,rate_hz=50,recharge_ms=6)
        self.assertEqual(p.starts_ms(),[5,25,45])
        self.assertAlmostEqual(p.end_ms,51.3)
        t,w=p.vectors(60)
        self.assertAlmostEqual(float(np.trapezoid(w,t)),0.,places=12)
        self.assertAlmostEqual(float(w.min()),-.05)
        with self.assertRaises(ValueError):Pulse(count=2,rate_hz=200,recharge_ms=6).vectors(60)

    def test_fires_on_needs_each_pulse(self):
        from simulation import fires_on
        p=Pulse(width_ms=.3,gap_ms=0,count=3,rate_hz=50,recharge_ms=6)
        t=np.arange(0,70,.01)
        v=np.full((9,len(t)),-60.)
        def spike(start):                   # outward: site 6 then site 7
            for site,delay in ((6,1.),(7,1.3)):
                v[site,(t>=start+delay)&(t<start+delay+.2)]=20
        crit=fires_on(p,(1,2))
        spike(25)
        result=dict(t_ms=t,v_mV=v,s_um=np.arange(9.))
        self.assertFalse(crit(result))
        spike(45)
        self.assertTrue(crit(result))

    def test_mrg_rows_come_from_upstream(self):
        from axons import mrg_table
        table=mrg_table()
        self.assertEqual(sorted(table)[:5],[5.7,7.3,8.7,10.,11.5])
        self.assertEqual(table[11.5]['deltax'],1250.)
        self.assertEqual(table[5.7]['axonD'],3.4)

    def test_window_centres_on_the_bipole(self):
        from recruitment import window
        line=np.column_stack([np.zeros(101),np.zeros(101),np.arange(101.)])
        points,distance,(a,b)=window(line,np.array([1.,0,50]),40)
        self.assertAlmostEqual(distance,1.)
        self.assertEqual((a,b),(30.,70.))
        np.testing.assert_allclose(points[[0,-1],2],[30,70])
        self.assertAlmostEqual(float(np.linalg.norm(np.diff(points,axis=0),axis=1).sum()),40.)
        with self.assertRaises(ValueError):window(line,np.array([0.,0,10]),40)


if __name__ == '__main__':unittest.main()
