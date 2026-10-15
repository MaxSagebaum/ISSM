/*!\file: solutionsequence_nonlinear.cpp
 * \brief: core of a non-linear solution, using fixed-point method
 */

#include "./solutionsequences.h"
#include "../toolkits/toolkits.h"
#include "../classes/classes.h"
#include "../shared/shared.h"
#include "../modules/modules.h"

#include "../classes/Inputs/TriaInput.h"

// #include </home/msagebaum/Kaiserslautern/Programms/issm/ISSM/externalpackages/codipack/codipackextra/include/codi/tools/validation/tapeOutput.hpp>

#include </home/msagebaum/Kaiserslautern/Programms/CoDiPack_issm/include/codi/tools/algorithms/base/noOpApplicationIO.hpp>
#include </home/msagebaum/Kaiserslautern/Programms/CoDiPack_issm/include/codi/tools/algorithms/fileIO/noOpFileIO.hpp>
#include </home/msagebaum/Kaiserslautern/Programms/CoDiPack_issm/include/codi/tools/algorithms/stateValidation.hpp>
//#include </home/msagebaum/Kaiserslautern/Programms/issm/ISSM/externalpackages/codipack/include/codi/tools/algorithms/base/noOpApplicationIOInterface.hpp>

using Tape = typename IssmDouble::Tape;
using Real = typename IssmDouble::Real;
using Identifier = typename IssmDouble::Identifier;
using VectorAccess = codi::VectorAccessInterface<Real, Identifier>;

// struct ADData_RevAcc;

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
		IssmDouble eps_res, eps_rel, eps_abs;

		int count;
		bool converged;

		Loads* savedloads;

		// // AD
		// bool was_active;
		// ADData_RevAcc* adData;

		void init(FemModel* mod, bool cl) {
			femmodel = mod;
			conserve_loads = cl;

			Kff = NULL;
			Kfs = NULL;
			ug = NULL;
			uf = NULL;
			old_uf = NULL;
			pf = NULL;
			df = NULL;
			ys = NULL;

			/*Recover parameters: */
			femmodel->parameters->FindParam(&min_mechanical_constraints, StressbalanceRiftPenaltyThresholdEnum);
			femmodel->parameters->FindParam(&max_nonlinear_iterations, StressbalanceMaxiterEnum);
			femmodel->parameters->FindParam(&eps_res, StressbalanceRestolEnum);
			femmodel->parameters->FindParam(&eps_rel, StressbalanceReltolEnum);
			femmodel->parameters->FindParam(&eps_abs, StressbalanceAbstolEnum);
			femmodel->parameters->FindParam(&configuration_type, ConfigurationTypeEnum);
			femmodel->UpdateConstraintsx();

			/*Were loads requested as output? : */
			savedloads = NULL;
			if (conserve_loads) {
				savedloads = static_cast<Loads*>(femmodel->loads->Copy());
				savedloads->Configure(femmodel->elements, savedloads, femmodel->nodes, femmodel->vertices, femmodel->materials,
															femmodel->parameters);
			}

			count = 0;
			converged = false;

			/*Start non-linear iteration using input velocity: */
			GetSolutionFromInputsx(&ug, femmodel);
			Reducevectorgtofx(&uf, ug, femmodel->nodes, femmodel->parameters);

			/*Update once again the solution to make sure that vx and vxold are similar (for next step in transient or
			 * steadystate)*/
			InputUpdateFromConstantx(femmodel, converged, ConvergedEnum);
			InputUpdateFromSolutionx(femmodel, ug);

			/*allocate the matrices once and reuse them per iteration*/
			if (femmodel->loads->numrifts == 0) {
				AllocateSystemMatricesx(&Kff, &Kfs, &df, &pf, femmodel);
			}
		}

		bool step(bool force_write = false) {
			// save pointer to old velocity
			delete old_uf;
			delete ug;

			old_uf = uf;

			if (femmodel->loads->numrifts) {
				AllocateSystemMatricesx(&Kff, &Kfs, &df, &pf, femmodel);
			}
			SystemMatricesx(&Kff, &Kfs, &pf, &df, NULL, femmodel, true);
			CreateNodalConstraintsx(&ys, femmodel->nodes);
			Reduceloadx(pf, Kfs, ys);
			femmodel->profiler->Start(SOLVER);
			Solverx(&uf, Kff, pf, old_uf, df, femmodel->parameters);
			femmodel->profiler->Stop(SOLVER);

			Mergesolutionfromftogx(&ug, uf, ys, femmodel->nodes, femmodel->parameters);
			delete ys;

			convergence(&converged, Kff, pf, uf, old_uf, eps_res, eps_rel, eps_abs);
			InputUpdateFromConstantx(femmodel, converged, ConvergedEnum);
			InputUpdateFromSolutionx(femmodel, ug);

			/*Clean up if rifts*/
			if (femmodel->loads->numrifts) {
				delete Kfs;
				delete Kff;
				delete pf;
				delete df;
			}

			ConstraintsStatex(&constraints_converged, &num_unstable_constraints, femmodel);
			if (VerboseConvergence())
				_printf0_("   number of unstable constraints: " << num_unstable_constraints << "\n");

			// rift convergence
			if (!constraints_converged) {
				if (converged) {
					if (num_unstable_constraints <= min_mechanical_constraints)
						converged = true;
					else
						converged = false;
				}
			}

			/*Increase count: */
			count++;
			if (force_write || converged == true) {
				femmodel->results->AddResult(
						new GenericExternalResult<int>(femmodel->results->Size() + 1, StressbalanceConvergenceNumStepsEnum, count));
				return false;
			}
			if (count >= max_nonlinear_iterations) {
				_printf0_("   maximum number of nonlinear iterations (" << max_nonlinear_iterations << ") exceeded\n");
				converged = true;
				femmodel->results->AddResult(new GenericExternalResult<int>(
						femmodel->results->Size() + 1, StressbalanceConvergenceNumStepsEnum, max_nonlinear_iterations));
				InputUpdateFromConstantx(femmodel, converged, ConvergedEnum);
				InputUpdateFromSolutionx(femmodel, ug);
				return false;
			}

			/*Set the matrix entries to zero if we do an other iteration*/
			if (femmodel->loads->numrifts == 0) {
				Kff->SetZero();
				Kfs->SetZero();
				df->Set(0);
				pf->Set(0);
			}

			return true;
		}

		void finalize() {
			/*delete matrices after the iteration loop*/
			if (femmodel->loads->numrifts == 0) {
				delete Kff;
				delete pf;
				delete df;
				delete Kfs;
			}

			if (VerboseConvergence())
				_printf0_("\n   total number of iterations: " << count << "\n");

			/*clean-up*/
			if (conserve_loads) {
				delete femmodel->loads;
				int index = femmodel->AnalysisIndex(configuration_type);
				femmodel->loads_list[index] = savedloads;
				femmodel->loads = savedloads;
			}
			delete uf;
			delete ug;
			delete old_uf;
		}
};

struct solutionsequence_nonlinear_app : public codi::algorithms::ApplicationInterface<IssmDouble> {
		using Type = IssmDouble;
		using Base = codi::algorithms::ApplicationInterface<Type>;

		using Real = codi::RealTraits::Real<Type>;
		using Res = codi::algorithms::Residuum<Real>;

		using InitFunc = std::function<void (Type& value)>;

		using IterFunc = std::function<void (Type& value, size_t pos)>;

		solutionsequence_nonlinear_state state;

		FemModel* fem_model;
		bool cl;

		std::vector<definitions> enumsY = {};
		std::vector<definitions> enumsX = {};
		std::vector<definitions> enumsP = {};
		std::vector<definitions> enumsZ = {};

		int analysis_enum;
		int configuration_enum;

		std::shared_ptr<codi::algorithms::NoOpFileIO> noFileIo = {std::make_shared<codi::algorithms::NoOpFileIO>(true)};
		codi::algorithms::StateBasedCheckpointManager<Type> cm;
		codi::algorithms::NoOpApplicationIO<Type> appIO = {};

		solutionsequence_nonlinear_app(FemModel* mod, bool cl) : Base(), fem_model(mod), cl(cl), cm(".", this, noFileIo) {}

		virtual ~solutionsequence_nonlinear_app() {}

		// ISSM copies/creates/interpolates the fields on a new time step. Do this before the algorithm starts.
		void touchInputs() {
			auto func = [&] (IssmDouble& value, size_t pos) {
				(void) value;
				(void) pos;
				// Do nothing.
			};
			iterateY(func);
			iterateX(func);
		}
		void prepare() {
			enumsX.push_back(MaterialsRheologyBbarEnum);
			enumsX.push_back(ThicknessEnum);
			enumsX.push_back(SurfaceEnum);
			enumsX.push_back(BaseEnum);

			enumsY.push_back(VxEnum);
			enumsY.push_back(VyEnum);

			enumsZ.push_back(PressureEnum);
			enumsZ.push_back(VelEnum);

			fem_model->parameters->FindParam(&analysis_enum,AnalysisTypeEnum);
			fem_model->parameters->FindParam(&configuration_enum,ConfigurationTypeEnum);

			touchInputs();
		}

		template<typename Func>
		int iterateEnum(Func&& func, definitions enum_value, int offset) {
			TriaInput* input = fem_model->inputs->GetTriaInput(enum_value);
			int total = input->N * input->M;
			for(int i = 0; i < total; i += 1) {
				func(input->values[i], offset + i);
			}

			return offset + total;
		}

		template<typename Func>
		int iterateEnumVec(Func&& func, std::vector<definitions>& enum_vec, int offset) {
			int next_offset = offset;
			for(definitions cur : enum_vec) {
				next_offset = iterateEnum(std::forward<Func>(func), cur, next_offset);
			}

			return next_offset;
		}

		virtual void iterateY(IterFunc&& func) { iterateEnumVec(func, enumsY, 0); }
		virtual void iterateX(IterFunc&& func) { iterateEnumVec(func, enumsX, 0); }
		virtual void iterateP(IterFunc&& func) { iterateEnumVec(func, enumsP, 0); }
		virtual void iterateZ(IterFunc&& func) { iterateEnumVec(func, enumsZ, 0); }

		// TODO: Optimize
		virtual size_t getSizeY() { return iterateEnumVec([](Type&, int){}, enumsY, 0); }
		virtual size_t getSizeX() { return iterateEnumVec([](Type&, int){}, enumsX, 0); }
		virtual size_t getSizeP() { return iterateEnumVec([](Type&, int){}, enumsP, 0); }
		virtual size_t getSizeZ() { return iterateEnumVec([](Type&, int){}, enumsZ, 0);  }

		virtual int getNumberOfGradientSeeds() {
			return 1;
		}

		virtual std::vector<double> getGradientSeed(int gradientId) {
			std::vector<double> seed(1, Real(1.0));
			return seed;
		}

		virtual void initialize() {
			auto func = [this] (IssmDouble& value, size_t pos) {
				(void) pos;
				Base::initFunc(value);
			};
			iterateX(func);
			iterateY(func);
			state.init(fem_model, cl);
		}
		virtual void evaluateG() {
			// Disable uf. It is used for non active computation.
			auto func = [&] (IssmDouble& value) {
				value = value.value();
			};
			iterateVector(func, state.uf);

			state.step();
		}
		virtual void evaluateF() {}
		virtual void evaluateP() {}

		virtual Res residuumY(std::vector<Real> const& v1, std::vector<Real> const& v2) { return Res{}; }
		virtual Res residuumX(std::vector<Real> const& v1, std::vector<Real> const& v2) { return Res{}; }
		virtual Res residuumP(std::vector<Real> const& v1, std::vector<Real> const& v2) { return Res{}; }

		virtual codi::algorithms::CheckpointManagerInterface* getCheckpointManager() { return &cm; }
		virtual codi::algorithms::ApplicationIOInterface<Type>* getIOInterface() { return &appIO; }

		virtual codi::algorithms::ApplicationHints getHints() {
			using codi::algorithms::ApplicationHintsFlags;

			return ApplicationHintsFlags::InitializationComputesP | ApplicationHintsFlags::InitializationRequired | ApplicationHintsFlags::PStateIsAvailable;
		}

		virtual int getIteration() { return state.count; }
		virtual void setIteration(int iter) {state.count = iter; }

		virtual void print(std::string const& line) { std::cout << line << std::endl; }
		virtual bool isConverged() {return state.converged; }
		virtual bool isStop() { return false;}

		virtual void getFDerivative(std::vector<std::vector<Real>>* df_dy = nullptr, std::vector<std::vector<Real>>* df_dx = nullptr, std::vector<std::vector<Real>>* df_dp = nullptr) {
			(void)df_dy;
			(void)df_dx;
			(void)df_dp;
		}

	private:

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
};

int call_count = 0;
void solutionsequence_nonlinear(FemModel* femmodel,bool conserve_loads){
	Tape& tape = IssmDouble::getTape();
#ifndef CODIPACK_TAG
	std::ofstream out("nonlinear.tapes", std::ofstream::app);
	Identifier start = tape.getIndexManager().getIndex(tape.getIndexManager().getLargestCreatedIndex());
#endif

	bool rev_acc = codi_global.has_reverseaccumulation;

	if(!rev_acc) {
		solutionsequence_nonlinear_state state = {};

		state.init(femmodel, conserve_loads);
		while(state.step()) {}
		state.finalize();
	} else {
		solutionsequence_nonlinear_app app(femmodel, conserve_loads);
		app.prepare();

#ifdef CODIPACK_TAG
		codi::algorithms::StateValidationSettings settings = {};
		settings.checkDoNotChangeYinP = true;
		settings.checkDoNotUseYinP = true;
		settings.initTag = 10;
		settings.iterationTagOffset = 100;
		settings.start = 0;
		settings.prefix = codi::StringUtil::format("tag_run_%03d_", call_count);
		codi::algorithms::StateValidation<IssmDouble> validation = {settings};

		validation.run(app);
		IssmDouble::getTape().setCurTag(1);

		auto setTag = [&tape] (IssmDouble& value, size_t pos) {
			(void)pos;

			tape.setTagOnVariable(value);
		};
		app.iterateX(setTag);
		app.iterateY(setTag);
		app.iterateP(setTag);
		app.iterateZ(setTag);
		#else

		codi::algorithms::PrimalEvaluationSettings settings = {};
		codi::algorithms::PrimalEvaluation<IssmDouble> primal = {settings};

		primal.run(app);

#endif
		app.state.finalize();
	}

#ifndef CODIPACK_TAG
	Identifier end = tape.getIndexManager().getIndex(tape.getIndexManager().getLargestCreatedIndex());
	out << "Call: " << call_count << " " << (end - start) << std::endl;
#endif

	call_count += 1;
}
