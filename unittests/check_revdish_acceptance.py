import ctypes
from types import SimpleNamespace
import liblibra_core as l

def run(accept=31,event=True,tsh=7):
 n=40;r=l.Random();ctypes.CDLL(None).srand(123)
 dv=l.dyn_variables(3,3,1,n)
 dv.init_nuclear_dyn_var(dict(init_type=3,q=[0.],p=[0.],mass=[2000.],force_constant=[.01],q_width=[1.],p_width=[1.],verbosity=-1),r)
 dv.init_amplitudes(dict(init_type=2,istates=[.4,.3,.3],istate=0,rep=1,is_nbra=0,verbosity=-1),r)
 ham=l.nHamiltonian(3,3,1);ham.add_new_children(3,3,1,n);ham.init_all(2,1)
 eye=l.CMATRIX(3,3);eye.load_identity();h=l.CMATRIX(3,3);h.set(1,1,.1);h.set(2,2,.2);z=l.CMATRIX(3,3)
 frame=SimpleNamespace(ham_adi=h,hvib_adi=h,nac_adi=z,time_overlap_adi=eye,basis_transform=eye)
 ham.compute_adiabatic(lambda *args:frame,l.MATRIX(1,n),{},1)
 rates=l.MATRIX(3,3)
 if event: rates.set(0,1,100.);rates.set(0,2,100.)
 p=dict(decoherence_algo=7,tsh_method=tsh,rep_tdse=1,rep_sh=1,decoherence_times_type=0,decoherence_rates=rates,dish_decoherence_event_option=0,hop_acceptance_algo=accept,Temperature=300.,momenta_rescaling_algo=0,dt=1.,num_electronic_substeps=1,ham_update_method=0,ham_transform_method=0,time_overlap_method=0,nac_update_method=0,hvib_update_method=0,force_method=0,electronic_integrator=-1,state_tracking_algo=-1,do_phase_correction=0)
 pr=l.dyn_control_params();pr.set_parameters(p)
 dv.update_basis_transform(ham);dv.update_amplitudes(pr);dv.update_density_matrix(pr);dv.allocate_dish();dv.allocate_fssh2();dv.save_curr_dm_into_prev()
 if not event:
  dv.init_amplitudes(dict(init_type=2,istates=[.8,.1,.1],istate=0,rep=1,is_nbra=0,verbosity=-1),r)
  dv.update_density_matrix(pr);dv.save_curr_dm_into_prev()
  dv.init_amplitudes(dict(init_type=2,istates=[.4,.3,.3],istate=0,rep=1,is_nbra=0,verbosity=-1),r)
 aux=l.nHamiltonian(ham)
 l.compute_dynamics(dv,p,ham,aux,lambda *args:frame,{},r,l.ThermostatList())
 c=dv.get_ampl_adi();seen=False
 for t in range(n):
  pops=[abs(c.get(i,t))**2 for i in range(3)]
  assert abs(sum(pops)-1)<1e-12
  if not event: assert all(abs(x-y)<1e-12 for x,y in zip(pops,[.4,.3,.3]))
  elif accept==31 or tsh==0: assert pops[0]==1 and dv.act_states[t]==0
  elif pops[0]<.5:
   assert abs(pops[1]-.5)<1e-12 and abs(pops[2]-.5)<1e-12
   assert dv.act_states[t] in (1,2);seen=True
 if accept==0 and tsh==7: assert seen
def test_rejected_event():
 run()

def test_accepted_complement():
 run(accept=0)

def test_ordinary_rejection():
 run(event=False)

def test_no_switch_recovery():
 run(tsh=0)

if __name__ == '__main__':
 test_rejected_event()
 test_accepted_complement()
 test_ordinary_rejection()
 test_no_switch_recovery()
 print('PASS: all four revDISH acceptance checks')
