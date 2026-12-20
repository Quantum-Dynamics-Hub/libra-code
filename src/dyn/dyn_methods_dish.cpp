/*********************************************************************************
* Copyright (C) 2018-2019 Alexey V. Akimov
*
* This file is distributed under the terms of the GNU General Public License
* as published by the Free Software Foundation, either version 2 of
* the License, or (at your option) any later version.
* See the file LICENSE in the root directory of this distribution
* or <http://www.gnu.org/licenses/>.
*
*********************************************************************************/
/**
  \file dyn_methods_dish.cpp
  \brief The file implements the decoherence-induced surface hopping (DISH) method
    
*/

#include <cmath>
#include <stdexcept>

#include "Surface_Hopping.h"
#include "Energy_and_Forces.h"
#include "dyn_decoherence.h"
#include "dyn_hop_acceptance.h"
#include "dyn_hop_proposal.h"
#include "../math_specialfunctions/libspecialfunctions.h"


/// liblibra namespace
namespace liblibra{

using namespace libspecialfunctions;

/// libdyn namespace
namespace libdyn{


vector<int> decoherence_event(MATRIX& coherence_time, MATRIX& coherence_interval, int decoherence_event_option, double dt, Random& rnd){
/**
  For each trajectory, identify eligible decoherence channels and select at most one.
  coherence_time - MATRIX(nst, ntraj): accumulated coherent age (atomic units).
  coherence_interval - MATRIX(nst, ntraj): channel lifetime tau (atomic units).
  decoherence_event_option: 0 - deterministic comparison of age with tau.
                            1 - Bernoulli event with probability 1-exp(-dt/tau).
  dt - timestep in atomic units; required by stochastic option 1.
  Rates are frozen over the step. The stochastic branch does not use age.
  Selecting only one eligible channel still limits simultaneous events.
  Return:
  For each trajectory:
  The selection of the states which will experience decoherence events (collapse or projection out)
  -1 means that no basis states have experienced the decoherence event for this trajectory

*/

  if(decoherence_event_option==1 && (!std::isfinite(dt) || dt < 0.0)){
    throw std::invalid_argument("decoherence_event: timestep must be finite and nonnegative");
  }
  int i,traj;
  int ntraj = coherence_time.n_cols;
  int nst = coherence_time.n_rows; 
  
  /// By default, set the indices of the states that "experience" decoherence events to -1
  /// In the analysis, if we encounter the index of -1, we'll know that no decoherence has happened
  /// and will simply continue the coherent evolution.
  vector<int> res(ntraj, -1); 

  for(traj=0; traj < ntraj; traj++){

    vector<int> which_decohere; /// which basis states shall experience the decoherence event

    /// Determine all basis states that may decohere at this point
    for(i=0;i<nst;i++){

      double tau = coherence_interval.get(i, traj);
      bool event = false;
      if(decoherence_event_option==0){
        event = coherence_time.get(i, traj) >= tau;
      }
      else if(decoherence_event_option==1){
        if(!(tau > 0.0)){
          throw std::invalid_argument("decoherence_event: stochastic lifetime must be positive");
        }
        double probability = -std::expm1(-dt / tau);
        event = rnd.uniform(0.0, 1.0) < probability;
      }
      if(event){ which_decohere.push_back(i); }

    }

    if(which_decohere.size()>0){

      /// Select only one of the basis states that will be experience the decoherence event.
      vector<int> selection(1,0);
      //randperm(which_decohere.size(), 1, selection);
      randperm(1, which_decohere.size(), selection);
      res[traj] = which_decohere[selection[0]];
    }

  }// for traj

  return res;

}

vector<int> decoherence_event(MATRIX& coherence_time, MATRIX& coherence_interval, Random& rnd){

  return decoherence_event(coherence_time, coherence_interval, 0, 0.0, rnd);

}
vector<int> dish(dyn_variables& dyn_var, nHamiltonian& ham, 
                 vector<MATRIX>& decoherence_rates,  dyn_control_params& prms,Random& rnd){


    MATRIX& q = *dyn_var.q;
    MATRIX& p = *dyn_var.p;
    CMATRIX& Coeff = *dyn_var.ampl_adi;
    MATRIX& invM = *dyn_var.iM;
    vector<int> act_states = dyn_var.act_states;
    MATRIX& coherence_time = *dyn_var.coherence_time;

    /// Advance coherence times
    coherence_time.add(-1, -1, prms.dt);

    int collapse_option = 0;

    int i,j, traj;
    int nst = Coeff.n_rows; 
    int ntraj = Coeff.n_cols;

    vector<int> old_states(ntraj,-1);
    vector<int> new_states(ntraj,-1);
    vector<int> proposed_states(ntraj,-1); // working variable
    vector<int> which_trajectories(1,-1);

    /// By default, the proposed states are assumed to be the current ones
    vector<int> final_states(act_states);  // this will be the result


    /// Update coherence intervals 
    MATRIX coherence_interval(nst, ntraj); 
    coherence_interval = coherence_intervals(Coeff, decoherence_rates);

//    cout<<"coherence_interval =\n";
//    coherence_interval.show_matrix();
 
    /// Determine which states may experience decoherence event
    /// If the decohered_states[traj] == -1, this means no basis states on the trajectory traj
    /// have experienced the decoherence event, othervise the variable will contain an index of 
    /// such state for each trajectory
    vector<int> decohered_states( decoherence_event(coherence_time, coherence_interval, prms.dish_decoherence_event_option, prms.dt, rnd) );

//    cout<<"coherence_time = \n"; coherence_time.show_matrix();
//    cout<<"Decohered states \n";
//    for(int a=0; a<decohered_states.size(); a++){ cout<<" "<<decohered_states[a]; } cout<<endl;
//    cout<<"======= In dish... ==========\n";

    for(traj=0; traj < ntraj; traj++){

      int istate = decohered_states[traj];

//      cout<<"   == Trajectory "<<traj<<"  decohered state: "<<istate<<" ===\n";

      /// Exclude the situation when no decoherence event occurs (-1)
      /// in those cases we just continue the coherent evolution
      if(istate>-1){

        /// No matter what happens with the wavefunctions or whether the hops are accepted,
        /// the cohrence interval is reset for the decohered state, since the state 
        /// has experienced a decoherence event
        coherence_time.set(istate, traj, 0.0);


        /// For both situations below, we'll be making some decisions stochastically, so the following
        /// variables will be needed:
        double prob = (std::conj(Coeff.get(istate, traj)) * Coeff.get(istate, traj) ).real();
        double ksi = rnd.uniform(0.0, 1.0);


        /// Now handle 2 situations: if the decohered state is the active one or if it is not
        ///
        /// Situation 1: Decohered state is the active state
        if(istate == act_states[traj]){

//            cout<<"=== Place 1: decohered state is the active one\n";

            if(ksi<=prob){   
//              cout<<" ... collapsing onto state "<<istate<<endl;
              /// Collapse the wavefunction onto the current active state, stay on that state - no hops
              collapse(Coeff, traj, act_states[traj], collapse_option); 
        //      coherence_time.set(istate, traj, 0.0);
            }
            else{

              /// Going to try to project out the current state and try hopping onto 
              /// some other state

              vector<int> possible_outcomes;
              //possible_outcomes = where_can_we_hop(traj, prms, q, p, invM, Coeff, /*projectors,*/ ham, act_states, rnd);
              possible_outcomes  = where_can_we_hop(traj, dyn_var, ham, prms, rnd);
             
              /// Transitions to some of the states are possible: then, we'll just need to determine where
              int num_allowed = possible_outcomes.size();

//              cout<<" ... can collapse onto: ";
//              for(j=0;j<num_allowed;j++){  cout<<possible_outcomes[j]<<"  "; }
//              cout<<endl;

              if(num_allowed > 0){

                /// Hop into one of the allowed states:
                MATRIX hop_probabilities(1, num_allowed);
 
                double norm = 0.0;
                for(int j=0;j<num_allowed;j++){
                    int jstate = possible_outcomes[j];
                    double pj = (std::conj(Coeff.get(jstate, traj)) * Coeff.get(jstate, traj) ).real();
                    norm += pj;
                    hop_probabilities.set(0, j, pj );
                }
                hop_probabilities *= 1.0/norm;


                double ksi2 = rnd.uniform(0.0, 1.0);
                int selected_state_index = hop(0, hop_probabilities, ksi2);

//                cout<<"  selected_state_index = "<<selected_state_index<<"  value = "<<possible_outcomes[selected_state_index]<<endl;

                /// We hop to this state
                final_states[traj] = possible_outcomes[selected_state_index];

                /// We project out the current active state
                project_out(Coeff, traj, istate); 
          //      coherence_time.set(istate, traj, 0.0);

              }/// num_allowed > 0
              /// There are no states to where the transitions are possible => do nothing
              else{ ;; } ///  Do nothing
              //else{ // Collapse onto the current active state
              //  collapse(Coeff, traj, act_states[traj], collapse_option);
            //    coherence_time.set(istate, traj, 0.0);
             // }

            }

        }

        /// Situation 2: Decohered state is an inactive state
        else{
//            cout<<"=== Place 2: decohered state is one of the inactive states\n";

            if(ksi<=prob){  // Try to collapse on the decohered state with the |C_istate|^2 probability
              /// The decohered state becomes the proposed state
              proposed_states[traj] = istate;
              which_trajectories[0] = traj;

              /// Decide if we can accept the transitions, the function below only checks the hopping for a single trajectory `traj`
              /// other elements of the input and output vector<int> variables (old_states, new_states, proposed_states) are irrelevant
              /// the variable `which_trajectories` instructs to handle only the current trajectory
              old_states = act_states;

              new_states = accept_hops(dyn_var, ham, proposed_states, old_states, prms, rnd, which_trajectories);

           
//              cout<<"proposed_state = "<<proposed_states[traj]<<"  accepted hop "<<new_states[traj]<<endl;

              /// The proposed transition can be accepted => collapse onto this state, hop onto this state
              if(new_states[traj] == proposed_states[traj]){

                /// Successfull hop - collapse onto this new state
                collapse(Coeff, traj, new_states[traj], collapse_option); 

                /// Mark the hop
                final_states[traj] = new_states[traj];
                //coherence_time.set(istate, traj, 0.0);
                coherence_time.set(final_states[traj], traj, 0.0);

              }
              else{  ;; }  /// Do nothing
              //else { coherence_time.set(istate, traj, 0.0); }

            }
            else{
              /// Project out the state from the superposition, no hops
              project_out(Coeff, traj, istate); 
              //coherence_time.set(istate, traj, 0.0);
            }

        }/// decohered state is the inactive state

      }// istate > -1
    
    }// for traj

//    cout<<"In DISH\n";
//    for(traj=0; traj < ntraj; traj++){
//      cout<<"itraj = "<<traj<<" act_state = "<<act_states[traj]<<" final_state = "<<final_states[traj]<<endl;
//    }
 

    return final_states;

}



void dish_rev2023(dyn_variables& dyn_var, nHamiltonian& ham, 
                  vector<MATRIX>& decoherence_rates,
                  dyn_control_params& prms,Random& rnd){
  vector<int> events;
  dish_rev2023(dyn_var, ham, decoherence_rates, prms, rnd, events);
}

void dish_rev2023(dyn_variables& dyn_var, nHamiltonian& ham,
                  vector<MATRIX>& decoherence_rates,
                  dyn_control_params& prms, Random& rnd, vector<int>& events){

  CMATRIX& Coeff = *dyn_var.ampl_adi;
  vector<int> act_states = dyn_var.act_states;
  MATRIX& coherence_time = *dyn_var.coherence_time;

  int collapse_option = 0;

  int i,j, traj;
  int nst = Coeff.n_rows;
  int ntraj = Coeff.n_cols;


  /// Advance coherence times
  coherence_time.add(-1, -1, prms.dt);
  /// Update coherence intervals
  MATRIX coherence_interval(nst, ntraj);
  // If it is Schwartz 1
  if(prms.decoherence_times_type==2 || prms.decoherence_times_type==4){
    for(traj=0; traj < ntraj; traj++){
      for(int i=0; i<nst; i++){
        double tt = 1e+10;
        if( fabs(decoherence_rates[traj].get(i,i))>0.0){ tt = 1.0/decoherence_rates[traj].get(i,i); }
        coherence_interval.set(i, traj, tt );
      }//nst
    }//ntraj
  }
  // Otherwise
  else {
    coherence_interval = coherence_intervals(Coeff, decoherence_rates);
  }

  // Determine the if any state may be subject to decoherence event
  vector<int> decohered_states( decoherence_event(coherence_time, coherence_interval, prms.dish_decoherence_event_option, prms.dt, rnd) );


  events = decohered_states; // Step-local control flow, not diagnostic state.

  // Handle
  for(traj=0; traj < ntraj; traj++){

    int istate = decohered_states[traj];

    /// Exclude the situation when no decoherence event occurs (-1)
    /// in those cases we just continue the coherent evolution
    if(istate>-1){ 

      /// The cohrence interval is reset for the decohered state, since the state
      /// has experienced a decoherence event
      coherence_time.set(istate, traj, 0.0);


      /// Compute the quantum probability of the decohered state
      double prob = (std::conj(Coeff.get(istate, traj)) * Coeff.get(istate, traj) ).real();
      double ksi = rnd.uniform(0.0, 1.0);

      /// with the |c_istate|^2 probability, collapse onto this state
      /// with the 1 - |c_istate|^2 probability project out this state
      if(ksi < prob){  collapse(Coeff, traj, istate, collapse_option);  }
      else{   project_out(Coeff, traj, istate);    }

    }// decoherence event is found
  }// for traj

}// dish_rev2023


vector<int> dish_hop_proposal(vector<int>& act_states, CMATRIX& Coeff, 
  MATRIX& coherence_time, vector<MATRIX>& decoherence_rates, Random& rnd){

    int i,traj;
    int nst = Coeff.n_rows; 
    int ntraj = Coeff.n_cols;


    /// Update coherence intervals 
    MATRIX coherence_interval(nst, ntraj); // for DISH
    coherence_interval = coherence_intervals(Coeff, decoherence_rates);
 
    /// Determine which states may experience decoherence event
    /// If the decohered_states[traj] == -1, this means no basis states on the trajectory traj
    /// have experienced the decoherence event, othervise the variable will contain an index of 
    /// such state for each trajectory
    vector<int> decohered_states( decoherence_event(coherence_time, coherence_interval, rnd) );


    /// By default, the proposed states are assumed to be the current ones
    vector<int> proposed_states(act_states);


    for(traj=0; traj < ntraj; traj++){

      int istate = decohered_states[traj];

      /// Exclude the situation when no decoherence event have occured (-1)
      /// in those cases we of course do not want to preject out those states
      if(istate>-1){

        /// No matter what happens with the wavefunctions, the cohrence interval 
        /// is reset for the decohered state, since the state has experienced decoherence event
        coherence_time.set(decohered_states[traj], traj, 0.0);


        /// Propose new discrete states: if the state that experiences decoherence is selected
        /// with the probability given by its SE population, it is considered a proposed hopping state
        /// If it is not selected - the current active states become the proposed states (hop to the same state)
        /// If no decoherence event has happened for a trajectory, the proposed states are set to be the current ones
        /// (also hop to the same state)
        /// The hops to the same states are generally excluded in the following states - so it would be the
        /// standard coherent evolution without hopping
        double prob = (std::conj(Coeff.get(istate, traj)) * Coeff.get(istate, traj) ).real();
        double ksi = rnd.uniform(0.0, 1.0);

        if(ksi<=prob){   
          proposed_states[traj] = decohered_states[traj];   
        }
        else{   
          /// Project out the decohered states if they aren't selected
          project_out(Coeff, traj, decohered_states[traj]); 
        }

      }// istate > -1
    
    }// for traj

    return proposed_states;

}

void dish_project_out_collapse(vector<int>& old_states, vector<int>& proposed_states, vector<int>& new_states, 
  CMATRIX& Coeff, MATRIX& coherence_time, int collapse_option){
/**
  To handle projections after the attempted hop: 
*/

  int ntraj = old_states.size();

  for(int traj=0; traj < ntraj; traj++){

    if(proposed_states[traj] != old_states[traj]){
      /// Attempted non-trivial hops

      if(new_states[traj] == proposed_states[traj]){
        /// Successfull hop - collapse onto this new state
        collapse(Coeff, traj, new_states[traj], collapse_option); 
      }
      else{
        /// Attempted hop was unsuccessful - project out the proposed state
        project_out(Coeff, traj, proposed_states[traj]); 
      }

    }
    else{  /// proposed_states[traj] == old_states[traj]
      /// Trivial hop = the proposed transition is to the starting state
      /// Just collapse onto that state

      collapse(Coeff, traj, old_states[traj], collapse_option); 

    }

/*
    if(new_states[traj] == old_states[traj]){   
        /// No transition occured

      if(proposed_states[traj] == old_states[traj]){    
        /// No attempted transition
        ; ; 
      }
      else if(proposed_states[traj] != old_states[traj]){    
        /// Attempted the hop, but didn't accept it - project out the proposed_state
        project_out(Coeff, traj, proposed_states[traj]); 
        coherence_time.set(proposed_states[traj], traj, 0.0);
      }

    }

    else if(new_states[traj] != old_states[traj]){   
      /// The transition to a new state has been accepted - collapse wfc
      /// onto this new state
      collapse(Coeff, traj, new_states[traj], collapse_option); 
      coherence_time.set(proposed_states[traj], traj, 0.0);
    }
*/

  }// for traj

}


}// namespace libdyn
}// liblibra

