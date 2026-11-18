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
#include </home/msagebaum/Kaiserslautern/Programms/CoDiPack_issm/include/codi/tools/algorithms/innerLoopSpecialHandling.h>
//#include </home/msagebaum/Kaiserslautern/Programms/issm/ISSM/externalpackages/codipack/include/codi/tools/algorithms/base/noOpApplicationIOInterface.hpp>

// #include </home/msagebaum/Kaiserslautern/Programms/ad_debugger/build_temp/install/include/ad_writer/json_writer.h>
// #include </home/msagebaum/Kaiserslautern/Programms/ad_debugger/build_temp/install/include/ad_writer/codi_tape_writer.hpp>

using Tape = typename IssmDouble::Tape;
using Real = typename IssmDouble::Real;
using Position = typename Tape::Position;
using Identifier = typename IssmDouble::Identifier;
using VectorAccess = codi::VectorAccessInterface<Real, Identifier>;
using ExtFunc = codi::ExternalFunction<Tape>;

// struct ADData_RevAcc;

// struct ReverseActionData {
// 		ad_writer::JsonWriter* writer = nullptr;
// 		ad_writer::CoDiTapeWriter<IssmDouble>* item = nullptr;

// 		using ES = codi::EventSystem<Tape>;
// 		using Handle = ES::Handle;

// 		int level = 0;

// 		Handle start_rec_handle = {};
// 		Handle stop_rec_handle = {};
// 		Handle eval_handle = {};

// 		static void actionStart(Tape* tape, void* d, VectorAccess* va) {
// 			ReverseActionData* self = static_cast<ReverseActionData*>(d);

// 			std::cout << "action start" << std::endl;
// 			if(1 == self->level) {
// 				self->item->stopTapeReverseEvaluationRecording();
// 				self->writer->finalize();
// 			} else if(2 == self->level) {
// 				ES::deregisterListener(self->eval_handle);
// 				ES::deregisterListener(self->start_rec_handle);
// 				ES::deregisterListener(self->stop_rec_handle);
// 			}
// 		}

// 		static void actionEnd(Tape* tape, void* d, VectorAccess* va) {
// 			ReverseActionData* self = static_cast<ReverseActionData*>(d);

// 			std::cout << "action end" << std::endl;
// 			if(1 == self->level) {
// 				self->item->startTapeReverseEvaluationRecording();
// 			} else if(2 == self->level) {
// 				self->start_rec_handle = ES::registerTapeStartRecordingListener(actionStartRecording, self);
// 				self->stop_rec_handle = ES::registerTapeStopRecordingListener(actionStopRecording, self);
// 				self->eval_handle = ES::registerTapeEvaluateListener(actionEvaluation, self);
// 			}
// 		}

// 		static void actionDelete(Tape* tape, void* d) {
// 			ReverseActionData* self = static_cast<ReverseActionData*>(d);

// 			delete self->writer;
// 			delete self;
// 		}

// 		static void actionNoDelete(Tape* tape, void* d) {
// 		}

// 		static void actionStartRecording(Tape& tape, void* d) {
// 			ReverseActionData* self = static_cast<ReverseActionData*>(d);

// 			std::cout << "action start recording" << std::endl;
// 			self->item->startTapeRecording();
// 		}

// 		static void actionStopRecording(Tape& tape, void* d) {
// 			ReverseActionData* self = static_cast<ReverseActionData*>(d);

// 			std::cout << "action stop recording" << std::endl;
// 			self->item->stopTapeRecording();
// 		}

// 		static void actionEvaluation(Tape&, Position const&, Position const&,
// 																 VectorAccess*, codi::EventHints::EvaluationKind,
// 																 codi::EventHints::Endpoint p, void* d) {

// 			ReverseActionData* self = static_cast<ReverseActionData*>(d);

// 			if(codi::EventHints::Endpoint::Begin == p) {
// 				std::cout << "action evluation start" << std::endl;
// 				self->item->startTapeReverseEvaluationRecording();
// 			} else if(codi::EventHints::Endpoint::End == p) {
// 				std::cout << "action evluation end" << std::endl;
// 				self->item->stopTapeReverseEvaluationRecording();
// 				self->writer->finalize();
// 			}
// 		}
// };

/** \copydoc codi::Namespace */
namespace codi {

	template<typename T_Type>
	struct ReverseReset {
		public:

			using Type = CODI_DD(T_Type, CODI_DEFAULT_LHS_EXPRESSION);
			using Tape = typename Type::Tape;  ///< See LhsExpressionInterface.

			using Real = typename Type::Real;
			using Identifier = CODI_DD(typename Type::Identifier, int);

			using ExtFunc = ExternalFunction<Tape>;        ///< Abbreviation for external function data.
			using IterCallback = typename ExtFunc::IterCallback;

		private:

			std::vector<Identifier> ids;
			std::string note;
			std::string filename;
			bool append;

			ReverseReset(std::vector<Identifier> const& ids, std::string const& note, std::string const &filename, bool append = true)
					: ids(ids), note(note), filename(filename), append(append) {}

		public:

			static void addReverseOutput(std::vector<Identifier> const& ids, std::string const& note, std::string const& filename, bool append = true) {
				ReverseReset* out = new ReverseReset(ids, note, filename, append);

				Tape& tape = Type::getTape();
				if(tape.isActive()) {
					tape.pushExternalFunction(
							ExtFunc::create(reverseOutput, out, deleteOutput, reverseOutput, noOutput, iterIds, noIterIds));
				}
			}

			static void addReverseOutput(Identifier const& id, std::string const& note, std::string const& filename, bool append = true) {
				std::vector<Identifier> ids = {id};
				addReverseOutput(ids, note, filename, append);
			}

		private:

			static void iterIds(Tape* tape, void* data, IterCallback callback, void* userData) {
				CODI_UNUSED(tape);

				ReverseReset* out = (ReverseReset*)data;
				for(Identifier& id : out->ids) {
					callback(&id, userData);
				}
			}

			static void noIterIds(Tape* tape, void* data, IterCallback callback, void* userData) {
				CODI_UNUSED(tape, data, callback, userData);
			}

			static void noOutput(Tape* tape, void* data, typename ExtFunc::VectorAccess* adjointInterface) {
				CODI_UNUSED(tape, data, adjointInterface);
			}

			static void reverseOutput(Tape* tape, void* data, typename ExtFunc::VectorAccess* adjointInterface) {
				CODI_UNUSED(tape);

				ReverseReset* out = (ReverseReset*)data;

				for(Identifier id : out->ids) {
					adjointInterface->resetAdjointVec(id);
				}
			}

			static void deleteOutput(Tape* tape, void* data) {
				CODI_UNUSED(tape);

				ReverseReset* out = (ReverseReset*)data;
				delete out;
			}
	};
}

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
		bool force_zero = false;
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
			bool r = true;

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
				r = false;
			}
			if (r && count >= max_nonlinear_iterations) {
				_printf0_("   maximum number of nonlinear iterations (" << max_nonlinear_iterations << ") exceeded\n");
				converged = true;
				femmodel->results->AddResult(new GenericExternalResult<int>(
						femmodel->results->Size() + 1, StressbalanceConvergenceNumStepsEnum, max_nonlinear_iterations));
				InputUpdateFromConstantx(femmodel, converged, ConvergedEnum);
				InputUpdateFromSolutionx(femmodel, ug);
				r = false;
			}

			/*Set the matrix entries to zero if we do an other iteration*/
			if (force_zero || femmodel->loads->numrifts == 0) {
				Kff->SetZero();
				Kfs->SetZero();
				df->Set(0);
				pf->Set(0);
			}

			return r;
		}

		void finalize() {
			// // Recompute here, to avoid dangling references. (Evalauted in regular tape context.)
			// InputUpdateFromSolutionx(femmodel, ug);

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

struct solutionsequence_nonlinear_app;

int global_checkpoint_counter = 0;

struct IssmCheckpoint : public codi::algorithms::DefaultCheckpoint<double> {
	public:

		using Base = codi::algorithms::DefaultCheckpoint<double>;
		using PassiveReal = double;  ///< Underlying computational type.

		int check_id = 0;

						/// Constructor.
		IssmCheckpoint(int iteration) : Base(iteration) {}

						/// \copydoc CheckpointHandle.
		int getIteration() const {
			return iteration;
		}

		template<typename App>
		void fillData(App& app) {
			solutionsequence_nonlinear_app& app_casts = dynamic_cast<solutionsequence_nonlinear_app&>(app);

			global_checkpoint_counter += 1;
			check_id = global_checkpoint_counter;
			app_casts.fem_model->CheckPointAD(check_id);
		}

		template<typename App>
		void restoreData(App& app) {
			solutionsequence_nonlinear_app& app_casts = dynamic_cast<solutionsequence_nonlinear_app&>(app);

			app_casts.fem_model->CheckPointAD(check_id);
		}
};

struct TestCheckpoint : public codi::algorithms::StateVectorCheckpoint<double> {
	public:

		using Base = codi::algorithms::StateVectorCheckpoint<double>;
		using PassiveReal = double;  ///< Underlying computational type.

		Vector<IssmDouble>* uf = nullptr;

						/// Constructor.
		TestCheckpoint(int iteration) : Base(iteration) {}

		~TestCheckpoint() {
			if(nullptr != uf) {
				delete uf;
			}
			uf = nullptr;
		}

						/// \copydoc CheckpointHandle.
		int getIteration() const {
			return iteration;
		}

		template<typename App>
		void fillData(App& app) {
			solutionsequence_nonlinear_app& app_cast = dynamic_cast<solutionsequence_nonlinear_app&>(app);

			if(4 < codi_global.reverseaccumulation_level) {
				if(nullptr != app_cast.state.uf) {
					uf = app_cast.state.uf->Duplicate();
				}
			}

			Base::fillData(app);
		}

		template<typename App>
		void restoreData(App& app) {
			Base::restoreData(app);

			solutionsequence_nonlinear_app& app_cast = dynamic_cast<solutionsequence_nonlinear_app&>(app);

			if(4 < codi_global.reverseaccumulation_level) {
				if(nullptr != uf) {
					uf->Copy(app_cast.state.uf);
				}
			}
			InputUpdateFromConstantx(app_cast.state.femmodel, false, ConvergedEnum);

			if(4 < codi_global.reverseaccumulation_level) {
				app_cast.state.finalize();
				app_cast.state.init(app_cast.fem_model, app_cast.cl);
			}
		}
};

struct solutionsequence_nonlinear_app : public codi::algorithms::ApplicationInterface<IssmDouble> {
		using Type = IssmDouble;
		using Base = codi::algorithms::ApplicationInterface<Type>;

		using Real = codi::RealTraits::Real<Type>;
		using Res = codi::algorithms::Residuum<Real>;

		using InitFunc = std::function<void (Type& value)>;

		using IterFunc = std::function<void (Type& value, size_t pos)>;

		//using CM = codi::algorithms::StateBasedCheckpointManager<Type>;
		using CM = codi::algorithms::DefaultCheckpointManager<Type, TestCheckpoint>;

		solutionsequence_nonlinear_state state;

		FemModel* fem_model;
		bool cl;

		std::vector<definitions> enumsY = {};
		std::vector<definitions> enumsX = {};
		std::vector<definitions> enumsP = {};
		std::vector<definitions> enumsZ = {};
		std::vector<definitions> enumsO = {};

		int analysis_enum;
		int configuration_enum;

		std::shared_ptr<codi::algorithms::NoOpFileIO> noFileIo = {std::make_shared<codi::algorithms::NoOpFileIO>(false)};
		CM cm;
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

			// Additional enums for machalling checkpoints
			enumsY.push_back(VxBaseEnum);
			enumsY.push_back(VxSurfaceEnum);
			enumsY.push_back(VyBaseEnum);
			enumsY.push_back(VySurfaceEnum);

			fem_model->parameters->FindParam(&analysis_enum,AnalysisTypeEnum);
			fem_model->parameters->FindParam(&configuration_enum,ConfigurationTypeEnum);

			touchInputs();
		}

		template<typename Func>
		int iterateEnum(Func&& func, definitions enum_value, int offset) {
			TriaInput* input = fem_model->inputs->GetTriaInput(enum_value);
			int total = 0;
			if(nullptr != input) {
				total = input->N * input->M;
				for(int i = 0; i < total; i += 1) {
					func(input->values[i], offset + i);
				}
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
		//virtual void iterateO(IterFunc&& func) { iterateEnumVec(func, enumsO, 0); }

		// TODO: Optimize
		virtual size_t getSizeY() { return iterateEnumVec([](Type&, int){}, enumsY, 0); }
		virtual size_t getSizeX() { return iterateEnumVec([](Type&, int){}, enumsX, 0); }
		virtual size_t getSizeP() { return iterateEnumVec([](Type&, int){}, enumsP, 0); }
		virtual size_t getSizeZ() { return iterateEnumVec([](Type&, int){}, enumsZ, 0);  }
		//virtual size_t getSizeO() { return iterateEnumVec([](Type&, int){}, enumsO, 0);  }

		virtual int getNumberOfGradientSeeds() {
			return 1;
		}

		virtual std::vector<double> getGradientSeed(int gradientId) {
			std::vector<double> seed(1, Real(1.0));
			return seed;
		}

		virtual void initialize() {
			int cur_configuration_enum;
			int cur_analysis_enum;
			fem_model->parameters->FindParam(&cur_analysis_enum,AnalysisTypeEnum);
			fem_model->parameters->FindParam(&cur_configuration_enum,ConfigurationTypeEnum);

			if(cur_configuration_enum != configuration_enum || cur_analysis_enum != analysis_enum) {
				fem_model->SetCurrentConfiguration(configuration_enum, analysis_enum);
			}

			// if(nullptr != Base::initFunc) {
			// 	auto func = [this] (IssmDouble& value, size_t pos) {
			// 		(void) pos;
			// 		Base::initFunc(value);
			// 	};
			// 	iterateX(func);
			// 	iterateY(func);
			// }


		}
		virtual void evaluateG() {
			// Disable uf. It is used for non active computation.
			auto func = [&] (IssmDouble& value) {
				value = value.value();
			};
			iterateVector(func, state.uf);

			state.step();
		}
		virtual void evaluateF() { evaluateG(); }
		virtual void evaluateP() { state.init(fem_model, cl); }

		Res computeRes(std::vector<Real> const& v1, std::vector<Real> const& v2) {
			Res local_res = Res::vectorBasedResiduum(v1, v2);
			local_res.l2 *= local_res.l2;

			ISSM_MPI_Allreduce(ISSM_MPI_IN_PLACE, &local_res.l1,1,ISSM_MPI_PDOUBLE,ISSM_MPI_SUM, IssmComm::GetComm());
			ISSM_MPI_Allreduce(ISSM_MPI_IN_PLACE, &local_res.l2,1,ISSM_MPI_PDOUBLE,ISSM_MPI_SUM, IssmComm::GetComm());
			ISSM_MPI_Allreduce(ISSM_MPI_IN_PLACE, &local_res.lMax,1,ISSM_MPI_PDOUBLE,ISSM_MPI_MAX, IssmComm::GetComm());

			local_res.l2 = std::sqrt(local_res.l2);

			return local_res;
		}

		virtual Res residuumY(std::vector<Real> const& v1, std::vector<Real> const& v2) { return computeRes(v1, v2); }
		virtual Res residuumX(std::vector<Real> const& v1, std::vector<Real> const& v2) { return computeRes(v1, v2); }
		virtual Res residuumP(std::vector<Real> const& v1, std::vector<Real> const& v2) { return computeRes(v1, v2); }

		virtual codi::algorithms::CheckpointManagerInterface* getCheckpointManager() { return &cm; }
		virtual codi::algorithms::ApplicationIOInterface<Type>* getIOInterface() { return &appIO; }

		virtual codi::algorithms::ApplicationHints getHints() {
			using codi::algorithms::ApplicationHintsFlags;

			return ApplicationHintsFlags::InitializationRequired | ApplicationHintsFlags::PComputationIsAvailable |
						 ApplicationHintsFlags::PRequiresY | ApplicationHintsFlags::PComputesY |
						 ApplicationHintsFlags::PStateIsAvailable | ApplicationHintsFlags::TempNewInitialization |
						 ((codi_global.reverseaccumulation_level == 2) ? ApplicationHintsFlags::TempNewInitialization : ApplicationHintsFlags::InitializationComputesP);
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

	int rev_acc_level = codi_global.reverseaccumulation_level;

	if(0 == rev_acc_level) {
		solutionsequence_nonlinear_state state = {};

		state.init(femmodel, conserve_loads);
		while(state.step()) {}
		state.finalize();
	} else {
		std::shared_ptr<solutionsequence_nonlinear_app> app = std::make_shared<solutionsequence_nonlinear_app>(femmodel, conserve_loads);
		app->prepare();
		app->state.force_zero = true;

		std::vector<int> ids = {};
		auto gatherIds = [&ids] (IssmDouble& value, int pos) {
			ids[pos] = value.getIdentifier();
		};

		ids.resize(app->getSizeY());
		app->iterateY(gatherIds);
		codi::ReverseFileOutput<IssmDouble>::addReverseOutput(ids, "", codi::StringUtil::format("y_before_%03d.dat", call_count),false);
		//codi::ReverseReset<IssmDouble>::addReverseOutput(ids, "", "blubl",false);
		ids.resize(app->getSizeX());
		app->iterateX(gatherIds);
		codi::ReverseFileOutput<IssmDouble>::addReverseOutput(ids, "", codi::StringUtil::format("x_before_%03d.dat", call_count),false);

#ifdef CODIPACK_TAG
		int outer_tag = IssmDouble::getTape().getCurTag();
		codi::algorithms::StateValidationSettings settings = {};
		settings.checkDoNotChangeYinP = false;
		settings.checkDoNotUseYinP = false;
		settings.initTag = 10;
		settings.iterationTagOffset = 100;
		settings.start = 0;
		settings.prefix = codi::StringUtil::format("tag_run_%03d_", call_count);
		codi::algorithms::StateValidation<IssmDouble> validation = {settings};

		auto setTag = [&tape] (IssmDouble& value, size_t pos) {
			(void)pos;

			tape.setTagOnVariable(value);
		};

		IssmDouble::getTape().setCurTag(settings.initTag);
		app->iterateX(setTag);
		app->iterateY(setTag);

		validation.run(*app.get());
		IssmDouble::getTape().setCurTag(outer_tag);

		app->iterateX(setTag);
		app->iterateY(setTag);
		app->iterateP(setTag);
		app->iterateZ(setTag);
		#else

		codi::algorithms::PrimalEvaluationSettings primal_settings = {};
		primal_settings.writePrimalResiduum = false;
		primal_settings.writeYOutputs = false;
		primal_settings.writeZOutputs = false;
		std::shared_ptr<codi::algorithms::PrimalEvaluation<IssmDouble>> primal = std::make_shared<codi::algorithms::PrimalEvaluation<IssmDouble>>(primal_settings);

		// ReverseActionData* data = new ReverseActionData();
		// data->writer = new ad_writer::JsonWriter(codi::StringUtil::format("tape_output_%03d", call_count));
		// ad_writer::TapeItemWriterOptions options = {};
		// ad_writer::TapeItemWriter::createStreams(data->writer, options);
		// data->item = new ad_writer::CoDiTapeWriter<IssmDouble>(data->writer, options);
		// data->level = rev_acc_level;

		// Tape& tape = IssmDouble::getTape();

		// tape.pushExternalFunction(ExtFunc::create(ReverseActionData::actionStart, data, ReverseActionData::actionDelete));

		// std::cout << "Special handling entry: " << call_count << std::endl;
		if(1 == rev_acc_level) {
			// data->item->startTapeRecording();
			primal->run(*app.get());
			// data->item->stopTapeRecording();
		} else if(2 == rev_acc_level){
			using CM = codi::algorithms::StateControlBasedCheckpointManager<IssmDouble>;
			//using CM = codi::algorithms::DefaultCheckpointManager<IssmDouble, IssmCheckpoint>;
			std::shared_ptr<CM> cm = std::make_shared<CM>(".", app.get(), app->noFileIo);
			codi::algorithms::BlackBoxSettings adjoint_settings = {};
			adjoint_settings.outputPrimalConvergence = false;
			std::shared_ptr<codi::algorithms::BlackBox<IssmDouble>> adjoint = std::make_shared<codi::algorithms::BlackBox<IssmDouble>>(adjoint_settings);
			codi::algorithms::InnerLoopSpecialHandlingSettings settings = {};
			codi::algorithms::InnerLoopSpecialHandling<IssmDouble> handling(primal, adjoint, app, cm, settings);

			handling.run(*app.get());
		} else if(3 == rev_acc_level){
			using CM = codi::algorithms::StateControlBasedCheckpointManager<IssmDouble>;
			//using CM = codi::algorithms::DefaultCheckpointManager<IssmDouble, IssmCheckpoint>;
			std::shared_ptr<CM> cm = std::make_shared<CM>(".", app.get(), app->noFileIo);
			codi::algorithms::BlackBoxWithCheckpointsSettings adjoint_settings = {};
			adjoint_settings.checkPrimalConvergence = true;
			adjoint_settings.verbose = false;
			adjoint_settings.end = 10000;
			std::shared_ptr<codi::algorithms::BlackBoxWithCheckpoints<IssmDouble>> adjoint = std::make_shared<codi::algorithms::BlackBoxWithCheckpoints<IssmDouble>>(adjoint_settings);
			codi::algorithms::InnerLoopSpecialHandlingSettings settings = {};
			codi::algorithms::InnerLoopSpecialHandling<IssmDouble> handling(primal, adjoint, app, cm, settings);

			handling.run(*app.get());
		} else if(4 == rev_acc_level){
			using CM = codi::algorithms::StateControlBasedCheckpointManager<IssmDouble>;
			//using CM = codi::algorithms::DefaultCheckpointManager<IssmDouble, IssmCheckpoint>;
			std::shared_ptr<CM> cm = std::make_shared<CM>(".", app.get(), app->noFileIo);
			codi::algorithms::ReverseAccumulationSettings adjoint_settings = {};
			adjoint_settings.outputConvergence = false;
			adjoint_settings.writeRestart = false;
			adjoint_settings.writeResults = false;
			adjoint_settings.maxIterations = codi_global.reverseaccumulation_max_steps;
			adjoint_settings.absThreshold = codi_global.reverseaccumulation_abs_tol.getValue();
			adjoint_settings.relThreshold = codi_global.reverseaccumulation_rel_tol.getValue();
			std::shared_ptr<codi::algorithms::ReverseAccumulation<IssmDouble>> adjoint = std::make_shared<codi::algorithms::ReverseAccumulation<IssmDouble>>(adjoint_settings);
			codi::algorithms::InnerLoopSpecialHandlingSettings settings = {};
			settings.is_rev_acc_handling = true;
			codi::algorithms::InnerLoopSpecialHandling<IssmDouble> handling(primal, adjoint, app, cm, settings);

			handling.run(*app.get());
		} else {
			codi::algorithms::CheckpointTestSettings settings = {};
			settings.checkpointIter = 0;
			settings.compareIter.clear();
			for(int i = 0; i <= rev_acc_level; i += 1) {
				settings.compareIter.push_back(i);
			}
			codi::algorithms::CheckpointTest<IssmDouble> cpt(settings);

			cpt.run(*app.get());
		}

		// tape.pushExternalFunction(ExtFunc::create(ReverseActionData::actionEnd, data, ReverseActionData::actionNoDelete));


		// std::cout << "Special handling exit." << std::endl;

		ids.resize(app->getSizeY());
		app->iterateY(gatherIds);
		codi::ReverseFileOutput<IssmDouble>::addReverseOutput(ids, "", codi::StringUtil::format("y_after_%03d.dat", call_count),false);
		ids.resize(app->getSizeX());
		app->iterateX(gatherIds);
		codi::ReverseFileOutput<IssmDouble>::addReverseOutput(ids, "", codi::StringUtil::format("x_after_%03d.dat", call_count),false);

#endif
		app->state.finalize();
	}

#ifndef CODIPACK_TAG
	Identifier end = tape.getIndexManager().getIndex(tape.getIndexManager().getLargestCreatedIndex());
	out << "Call: " << call_count << " " << (end - start) << std::endl;
#endif

	call_count += 1;
}
