/*!\file: solutionsequence_nonlinear.cpp
 * \brief: core of a non-linear solution, using fixed-point method
 */

#include "./solutionsequences.h"
#include "../toolkits/toolkits.h"
#include "../classes/classes.h"
#include "../shared/shared.h"
#include "../modules/modules.h"

#include "../classes/Inputs/TriaInput.h"

#include </work/sagebaum/issm/ISSM_gcc14/externalpackages/codipack/codipackextra/include/codi/tools/validation/tapeOutput.hpp>

using Tape = typename IssmDouble::Tape;
using Real = typename IssmDouble::Real;
using Identifier = typename IssmDouble::Identifier;
using VectorAccess = codi::VectorAccessInterface<Real, Identifier>;

struct ADData_RevAcc;

struct solutionsequence_nonlinear_state {
		/* Arguments */
		FemModel* femmodel;
		bool conserve_loads;

		/*intermediary: */
		Matrix<IssmDouble>* Kff;
		Matrix<IssmDouble>* Kfs;
		Vector<IssmDouble>* ug;
		Vector<IssmDouble>* uf;
		Vector<IssmDouble>* old_uf;
		Vector<IssmDouble>* pf;
		Vector<IssmDouble>* df;
		Vector<IssmDouble>* ys;

		int constraints_converged;
		int num_unstable_constraints;

		/*parameters:*/
		int min_mechanical_constraints;
		int max_nonlinear_iterations;
		int configuration_type;
		IssmDouble eps_res,eps_rel,eps_abs;

		int  count;
		bool converged;

		Loads* savedloads;

		// AD
		bool was_active;
		ADData_RevAcc* adData;

		void init(FemModel* mod, bool cl) {
			femmodel = mod;
			conserve_loads = cl;

			Kff = NULL;
			Kfs = NULL;
			ug  = NULL;
			uf  = NULL;
			old_uf = NULL;
			pf  = NULL;
			df  = NULL;
			ys  = NULL;

			/*Recover parameters: */
			femmodel->parameters->FindParam(&min_mechanical_constraints,StressbalanceRiftPenaltyThresholdEnum);
			femmodel->parameters->FindParam(&max_nonlinear_iterations,StressbalanceMaxiterEnum);
			femmodel->parameters->FindParam(&eps_res,StressbalanceRestolEnum);
			femmodel->parameters->FindParam(&eps_rel,StressbalanceReltolEnum);
			femmodel->parameters->FindParam(&eps_abs,StressbalanceAbstolEnum);
			femmodel->parameters->FindParam(&configuration_type,ConfigurationTypeEnum);
			femmodel->UpdateConstraintsx();

			/*Were loads requested as output? : */
	    savedloads=NULL;
	    if(conserve_loads){
	    	savedloads = static_cast<Loads*>(femmodel->loads->Copy());
	    	savedloads->Configure(femmodel->elements, savedloads, femmodel->nodes, femmodel->vertices, femmodel->materials, femmodel->parameters);
	    }

			count = 0;
			converged=false;

			/*Start non-linear iteration using input velocity: */
			GetSolutionFromInputsx(&ug,femmodel);
			Reducevectorgtofx(&uf, ug, femmodel->nodes,femmodel->parameters);

			/*Update once again the solution to make sure that vx and vxold are similar (for next step in transient or steadystate)*/
			InputUpdateFromConstantx(femmodel,converged,ConvergedEnum);
			InputUpdateFromSolutionx(femmodel,ug);

			/*allocate the matrices once and reuse them per iteration*/
			if(femmodel->loads->numrifts == 0){
				AllocateSystemMatricesx(&Kff,&Kfs,&df,&pf,femmodel);
			}
		}

		void initAD();
		void finalizeAD();

		bool step(bool force_write = false) {
			//save pointer to old velocity
			delete old_uf;
			delete ug;

			old_uf=uf;

			if(femmodel->loads->numrifts){
				AllocateSystemMatricesx(&Kff,&Kfs,&df,&pf,femmodel);
			}
			SystemMatricesx(&Kff,&Kfs,&pf,&df,NULL,femmodel, true);
			CreateNodalConstraintsx(&ys,femmodel->nodes);
			Reduceloadx(pf, Kfs, ys);
			femmodel->profiler->Start(SOLVER);
			Solverx(&uf, Kff, pf, old_uf, df, femmodel->parameters);
			femmodel->profiler->Stop(SOLVER);

			Mergesolutionfromftogx(&ug, uf,ys,femmodel->nodes,femmodel->parameters);delete ys;

			convergence(&converged,Kff,pf,uf,old_uf,eps_res,eps_rel,eps_abs);
			InputUpdateFromConstantx(femmodel,converged,ConvergedEnum);
			InputUpdateFromSolutionx(femmodel,ug);

			/*Clean up if rifts*/
			if(femmodel->loads->numrifts){
				delete Kfs; delete Kff; delete pf; delete df;
			}

			ConstraintsStatex(&constraints_converged,&num_unstable_constraints,femmodel);
			if(VerboseConvergence()) _printf0_("   number of unstable constraints: " << num_unstable_constraints << "\n");

			//rift convergence
			if (!constraints_converged) {
				if (converged){
					if (num_unstable_constraints <= min_mechanical_constraints) converged=true;
					else converged=false;
				}
			}

			/*Increase count: */
			count++;
			if(force_write || converged==true){
				femmodel->results->AddResult(new GenericExternalResult<int>(femmodel->results->Size()+1,StressbalanceConvergenceNumStepsEnum,count));
				return false;
			}
			if(count>=max_nonlinear_iterations){
				_printf0_("   maximum number of nonlinear iterations (" << max_nonlinear_iterations << ") exceeded\n");
				converged=true;
				femmodel->results->AddResult(new GenericExternalResult<int>(femmodel->results->Size()+1,StressbalanceConvergenceNumStepsEnum,max_nonlinear_iterations));
				InputUpdateFromConstantx(femmodel,converged,ConvergedEnum);
				InputUpdateFromSolutionx(femmodel,ug);
				return false;
			}

			/*Set the matrix entries to zero if we do an other iteration*/
			if(femmodel->loads->numrifts==0){
				Kff->SetZero();
				Kfs->SetZero();
				df->Set(0);
				pf->Set(0);
			}

			return true;

		}

		void finalize() {
			/*delete matrices after the iteration loop*/
			if(femmodel->loads->numrifts==0){
				delete Kff; delete pf; delete df; delete Kfs;
			}

			if(VerboseConvergence()) _printf0_("\n   total number of iterations: " << count << "\n");

			/*clean-up*/
			if(conserve_loads){
				delete femmodel->loads;
				int index=femmodel->AnalysisIndex(configuration_type);
				femmodel->loads_list[index]=savedloads;
				femmodel->loads=savedloads;
			}
			delete uf;
			delete ug;
			delete old_uf;
		}

};

struct ADData_RevAcc {
		std::vector<Identifier> u_in_ids;
		std::vector<Identifier> y_in_ids;
		std::vector<Identifier> y_out_ids;

		std::vector<Real> u_in_v;
		std::vector<Real> y_out_v;


		FemModel* fem_model;
		bool conserve_loads;

		std::array<definitions, 1> enumsControl;
		std::array<definitions, 2> enumsStatus;

		void init(FemModel* fem, bool cl) {
			fem_model = fem;
			conserve_loads = cl;
			enumsControl[0] = MaterialsRheologyBbarEnum;

			enumsStatus[0] = VxEnum;
			enumsStatus[1] = VyEnum;
		}

		void gatherControlIds() {
			auto func = [&] (IssmDouble& value) {
				u_in_ids.push_back(value.getIdentifier());
			};
			iterateControl(func);
		}

		void gatherControlValues() {
			auto func = [&] (IssmDouble& value) {
				u_in_v.push_back(value.getValue());
			};
			iterateControl(func);
		}

		void gatherStatusInIds(Vector<IssmDouble>* vec) {
			auto func = [&] (IssmDouble& value) {
				y_in_ids.push_back(value.getIdentifier());
			};
			iterateStatus(func, vec);
		}

		void gatherStatusOutIds(Vector<IssmDouble>* vec) {
			Tape& tape = IssmDouble::getTape();
			auto func = [&] (IssmDouble& value) {
				tape.registerExternalFunctionOutput(value);
				y_out_ids.push_back(value.getIdentifier());
			};
			iterateStatus(func, vec);
		}


		void gatherStatusOutValues(Vector<IssmDouble>* vec) {
			Tape& tape = IssmDouble::getTape();
			auto func = [&] (IssmDouble& value) {
				y_out_v.push_back(value.getValue());
			};
			iterateStatus(func, vec);
		}

		void registerControlInIds(std::vector<Identifier>& ids) {
			Tape& tape = IssmDouble::getTape();
			auto func = [&] (IssmDouble& value) {
				tape.registerInput(value);
				ids.push_back(value.getIdentifier());
			};
			iterateControl(func);
		}

		void registerStatusInIds(Vector<IssmDouble>* vec, std::vector<Identifier>& ids) {
			Tape& tape = IssmDouble::getTape();
			auto func = [&] (IssmDouble& value) {
				tape.registerInput(value);
				ids.push_back(value.getIdentifier());
			};
			iterateStatus(func, vec);
		}

		void registerStatusOutIds(Vector<IssmDouble>* vec, std::vector<Identifier>& ids) {
			Tape& tape = IssmDouble::getTape();
			auto func = [&] (IssmDouble& value) {
				tape.registerOutput(value);
				ids.push_back(value.getIdentifier());
			};
			iterateStatus(func, vec);
		}

		void setControlValues() {
			Tape& tape = IssmDouble::getTape();
			int pos = 0;
			auto func = [&] (IssmDouble& value) {
				value.value() = u_in_v[pos];
				pos += 1;
			};
			iterateControl(func);
		}

		void setStatusValues(Vector<IssmDouble>* vec) {
			Tape& tape = IssmDouble::getTape();
			int pos = 0;
			auto func = [&] (IssmDouble& value) {
				value.value() = y_out_v[pos];
				pos += 1;
			};
			iterateStatus(func, vec);
		}

		void getAdjoint(std::vector<Real>& vec, VectorAccess* vi, std::vector<Identifier>& ids) {
			int vec_dim = vi->getVectorSize();

			for(int i = 0; i < ids.size(); i += 1) {
				vi->getAdjointVec(ids[i], &vec[i * vec_dim]);
				vi->resetAdjointVec(ids[i]);
			}
		}

		void updateAdjoint(std::vector<Real>& vec, VectorAccess* vi, std::vector<Identifier>& ids) {
			int vec_dim = vi->getVectorSize();

			for(int i = 0; i < ids.size(); i += 1) {
				vi->updateAdjointVec(ids[i], &vec[i * vec_dim]);
			}
		}

		void reverse(Tape* tape, VectorAccess* vi) {

			Tape temp_tape = {};
			Tape& global_tape = IssmDouble::getTape();

			global_tape.swap(temp_tape);

			setControlValues();
			setStatusValues(nullptr);

			solutionsequence_nonlinear_state state;
			state.init(fem_model, conserve_loads);

			std::vector<Identifier> rev_acc_u_in_ids;
			std::vector<Identifier> rev_acc_y_in_ids;
			std::vector<Identifier> rev_acc_y_out_ids;

			// Record tape
      global_tape.setActive();
			auto func = [&] (IssmDouble& value) {
				value = value.value();
			};
      iterateVector(func, state.uf);

			registerStatusInIds(state.uf, rev_acc_y_in_ids);
			registerControlInIds(rev_acc_u_in_ids);

      codi::TapeOutput<IssmDouble> tapeOutput = {};
      static int counter = 0;
      std::string name = "tape_" + std::to_string(counter);
      tapeOutput.startStatementRecording(name, true, true, true, true);
      tapeOutput.startEvaluationReverseRecordingDuringEvaluation(name + "_eval", true, true, true);
      counter += 1;

      auto start = IssmDouble::getTape().getPosition();
      for(;;){
        bool con = state.step();
        if(!con) {
          break;
        }
      }
      tapeOutput.stopStatementRecording();
      tapeOutput.stopEvaluationReverseRecordingDuringEvaluation();
			//state.step(false);
			//state.step(true);

			registerStatusOutIds(state.uf, rev_acc_y_out_ids);
      global_tape.setPassive();
			state.finalize();

			// Reverse accumulation procedure
			int vec_dim = vi->getVectorSize();
			std::vector<Real> lambda_old(y_in_ids.size() * vec_dim);
			std::vector<Real> lambda(y_in_ids.size() * vec_dim);
			std::vector<Real> f_b(y_in_ids.size() * vec_dim);
			std::vector<Real> u_b(u_in_ids.size() * vec_dim);

			std::vector<Real> norms(vec_dim * 2); // l2 norm and inf norm
			std::vector<Real> norms_max(vec_dim); // Maximum of norms for relative norm

			getAdjoint(f_b, vi, y_out_ids);
			lambda = f_b;

			codi::CustomAdjointVectorInterface<IssmDouble>* adjoints = createAdjoints(vec_dim);
			VectorAccess* cur_vi = adjoints->getVectorInterface();

			for(int step = 0; step < 1; step += 1) {
			//for(int step = 0; step < state.max_nonlinear_iterations; step += 1) {
				lambda_old = lambda;

				// Evaluate dG/d(y,u)
				updateAdjoint(lambda_old, cur_vi, rev_acc_y_out_ids);
				adjoints->evaluate();
				getAdjoint(lambda, cur_vi, rev_acc_y_in_ids);
				getAdjoint(u_b, cur_vi, rev_acc_u_in_ids);

				// Add df/dy
				for(size_t i = 0; i < lambda.size(); i += 1) {
					lambda[i] += f_b[i];
				}

				computeNorm(lambda, lambda_old, norms, vec_dim);
				bool converged = true;
				for(int i = 0; i < vec_dim; i += 1) {
					if(step != 0) {
						converged &= (norms[i] / norms_max[i]) < state.eps_rel;           // L2 convergence
					}
					norms_max[i] = std::max(norms_max[i], norms[i]);

					converged &= norms[i + vec_dim] < state.eps_abs; // LInf convergence
				}

				if(converged) {
					break;
				}
			}

			updateAdjoint(u_b, vi, u_in_ids);

			delete adjoints;

			global_tape.swap(temp_tape);
		}

		void push() {
			IssmDouble::getTape().pushExternalFunction(codi::ExternalFunction<Tape>::create(eval_reverse, this, free));
		}

		static void eval_reverse(Tape* tape, void* d, VectorAccess* vi) {
			ADData_RevAcc* data = (ADData_RevAcc*)d;

			data->reverse(tape, vi);
		}

		static void free(Tape* tape, void* d) {
			ADData_RevAcc* data = (ADData_RevAcc*)d;

			delete data;
		}

	protected:

		void computeNorm(std::vector<Real> const& lambda, std::vector<Real> const& lambda_old, std::vector<Real>& norms, int vec_dim) {
			for(Real& v : norms) {
				v = 0.0;
			}

			int dim_pos = 0;
			for(size_t i = 0; i < lambda.size(); i += 1) {
				Real diff = std::abs(lambda_old[i] - lambda[i]);
				norms[dim_pos] += diff * diff;
				norms[dim_pos + vec_dim] = std::max(norms[dim_pos + vec_dim], diff);

				dim_pos = (dim_pos + 1) % vec_dim;
			}

			for(int i = 0; i < vec_dim; i += 1) {
				norms[i] = std::sqrt(norms[i]);
			}
		}

		template<typename Func>
		void iterateControl(Func&& func) {
			for(definitions cur : enumsControl) {
				iterateEnum(func, cur);
			}
		}

		template<typename Func>
		void iterateStatus(Func&& func, Vector<IssmDouble>* vec) {
			for(definitions cur : enumsStatus) {
				iterateEnum(func, cur);
			}
			//iterateVector(func, vec);
		}

		template<typename Func>
		void iterateEnum(Func&& func, int enum_value) {
			TriaInput* input = fem_model->inputs->GetTriaInput(enum_value);
			for(int i = 0; i < input->N * input->M; i += 1) {
				func(input->values[i]);
			}
		}

		template<typename Func>
		void iterateVector(Func&& func, Vector<IssmDouble>* vec) {
			int local_size;
			IssmDouble* array;
			vec->GetLocalSize(&local_size);
			array = vec->GetLocalArray();
			for(int i = 0; i < local_size; i += 1) {
				func(array[i]);
			}
		}

		codi::CustomAdjointVectorInterface<IssmDouble>* createAdjoints(int vec_dim) {
#define CREATE(dim) return new codi::CustomAdjointVectorHelper<IssmDouble, codi::Direction<Real, dim>>();

			switch(vec_dim) {
				case 1: CREATE(1); break;
				case 2: CREATE(2); break;
				case 3: CREATE(3); break;
				case 4: CREATE(4); break;
				case 5: CREATE(5); break;
				case 6: CREATE(6); break;
				case 7: CREATE(7); break;
				case 8: CREATE(8); break;
				default:
					// TODO: Throw error
					break;
			}

			return nullptr;

#undef CREATE
		}

};

void solutionsequence_nonlinear_state::initAD() {
	Tape& tape = IssmDouble::getTape();
	was_active = tape.isActive();
	tape.setPassive();
	adData = new ADData_RevAcc();
	adData->init(femmodel, conserve_loads);
	adData->gatherControlIds();
	adData->gatherControlValues();
	adData->gatherStatusInIds(uf);
		adData->gatherStatusOutValues(uf);
}

void solutionsequence_nonlinear_state::finalizeAD() {
	Tape& tape = IssmDouble::getTape();

	if(was_active) {
		tape.setActive();

		adData->gatherStatusOutIds(uf);
		//adData->gatherStatusOutValues(uf);
		adData->push();
	} else {
		delete adData;
	}
}

template<typename Func>
void iterateEnum(Func&& func, int enum_value, FemModel* fem) {
	TriaInput* input = fem->inputs->GetTriaInput(enum_value);
	for(int i = 0; i < input->N * input->M; i += 1) {
		func(input->values[i]);
	}
}
void registerInputs(int enum_value, FemModel* fem) {
	Tape& tape = IssmDouble::getTape();
	auto func = [&] (IssmDouble& value) {
    if(value.getIdentifier() == 0) {
      tape.registerInput(value);
    }
	};
	iterateEnum(func, enum_value, fem);
}

void solutionsequence_nonlinear(FemModel* femmodel,bool conserve_loads){
  codi::TapeOutput<IssmDouble>* tapeOutput;
  bool rev_acc = codi_global.has_reverseaccumulation;
	solutionsequence_nonlinear_state state;
	state.init(femmodel, conserve_loads);
  if(rev_acc) {
	  state.initAD();
  } else {
    registerInputs(VxEnum, femmodel);
    registerInputs(VyEnum, femmodel);
    registerInputs(MaterialsRheologyBbarEnum, femmodel);
    static int counter = 0;
    std::string name = "tape_" + std::to_string(counter);
    tapeOutput = new codi::TapeOutput<IssmDouble>();
    tapeOutput->startStatementRecording(name, true, true, true, true);
    tapeOutput->startEvaluationReverseRecordingDuringEvaluation(name + "_eval", true, true, true);
    counter += 1;
  }

	for(;;){
		bool con = state.step();
		if(!con) {
			break;
		}
	}
  if(rev_acc) {
	  state.finalizeAD();
  }
  else {
    ADData_RevAcc data;
    data.init(femmodel, conserve_loads);
    data.gatherStatusInIds(nullptr);
    tapeOutput->stopStatementRecording();
    tapeOutput->stopEvaluationReverseRecordingDuringEvaluation();
  }
	state.finalize();
}
