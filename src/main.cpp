#include <iostream>
#include <string>
#include <chrono>
#include <iomanip>
#include <stdexcept>
#include <thread>

// Core Engines
#include "collatz/CollatzMap.h"
#include "collatz/CollatzVector.h"
#include "collatz/CollatzMultiThread.h"

// Archived Exploratory Modules (cut from Phase 4 single-claim headline; kept runnable for reproducibility)
#include "research/archive/ReverseTreeExplorer.hpp"
#include "research/archive/OddToOddAnalyzer.hpp"
#include "research/archive/ResidueAnalyzer.hpp"
#include "research/archive/NearCounterexampleDetector.hpp"
#include "research/archive/GraphAnalyzer.hpp"
#include "research/archive/StatisticalAnalyzer.hpp"
#include "research/DataExporter.hpp"
#include "research/archive/GrowthEstimator.hpp"
#include "research/archive/BinaryPatternAnalyzer.hpp"
// Legacy Phase 2 Modules (Archived)
#include "research/archive/CollatzFeatureEngine.hpp"
#include "research/archive/DifficultyPredictor.hpp"
#include "research/archive/OutlierEngine.hpp"
#include "research/archive/ResidueEvolutionAnalyzer.hpp"
#include "research/archive/FeatureImportanceAnalyzer.hpp"
#include "research/archive/HeatmapGenerator.hpp"
#include "research/archive/AdvancedBinaryAnalyzer.hpp"
#include "research/archive/ReportGenerator.hpp"
#include "research/archive/OddToOddDriftSpectrum.hpp"
#include "research/archive/GrowthConvergenceAnalyzer.hpp"
#include "research/archive/OutlierTrajectoryAnalyzer.hpp"
#include "research/archive/TheoremCheckAnalyzer.hpp"
#include "research/archive/V2MarkovAnalyzer.hpp"
#include "research/archive/DriftLawAnalyzer.hpp"
// Active Finite-Size Drift Scaling & 128-bit Certified Modules
#include "research/DriftConvergenceAnalyzer.hpp"
#include "research/FiniteSizeFitAnalyzer.hpp"
#include "research/PredictionAuditor.hpp"
#include "research/AsymptoticLawExplorer.hpp"
#include "research/ResidualStructureAnalyzer.hpp"
#include "research/OscillationSignificanceAnalyzer.hpp"
#include "research/StabilityAnalyzer.hpp"
#include "research/InfluenceAnalyzer.hpp"
#include "research/EndpointSensitivityAnalyzer.hpp"
#include "research/BootstrapConfidenceEngine.hpp"
#include "research/TwoAdicSieveVerifier.hpp"
#include "research/FastDriftResearchModule.hpp"
#include "research/RecordSieveAnalyzer.hpp"
#include "research/GeneralizedCollatzAnalyzer.hpp"
#include "research/DriftCumulantAnalyzer.hpp"
#include "research/ThreeAdicTransferAnalyzer.hpp"
#include "research/GlideSieveAnalyzer.hpp"
#include "research/LargeDeviationAnalyzer.hpp"
#include "research/CoalescenceAnalyzer.hpp"
#include "research/CRTAdicCouplingAnalyzer.hpp"
#include "research/DiophantineCycleProver.hpp"

using namespace collatz;
using namespace collatz::research;
using namespace std;
using namespace std::chrono;

void print_help() {
    cout << "========================================================\n";
    cout << "   Collatz Computational Mathematics Research Platform  \n";
    cout << "========================================================\n";
    cout << "Usage: ./collatz.exe [module] [args...]\n\n";
    cout << "--- Core Modules ---\n";
    cout << "  benchmark          <limit>               Run extreme performance benchmarks\n";
    cout << "  tree               <depth>               Generate the Reverse Collatz Tree\n";
    cout << "  growth             <start> <end>         Fit logN(d) vs d using Least Squares\n";
    cout << "  oddtoodd           <limit>               Analyze the Compressed Odd-to-Odd Map\n";
    cout << "  residue            <limit> <modulo>      Analyze residue classes\n";
    cout << "  binary             <limit> <modulo>      Correlate difficulty with binary patterns\n";
    cout << "  near_cex           <limit>               Detect near counterexamples\n";
    cout << "  graph              <limit>               Build graph and run cycle detection\n";
    cout << "  stats              <limit>               Verify v_2 probability distributions\n";
    cout << "--- Predictive Modules ---\n";
    cout << "  predict            <limit>               Predict stopping times; compute MAE/MSE/R^2\n";
    cout << "  outliers           <limit>               Find numbers least explained by the model\n";
    cout << "  residue_evolution  <mod_start> <mod_end> Track hardest/easiest across moduli\n";
    cout << "  importance         <limit>               LOO + Permutation feature importance\n";
    cout << "  heatmap            <modulus>             Difficulty heatmap + Graphviz DOT\n";
    cout << "  advanced_binary    <limit> <modulo>      19-feature advanced binary analysis\n";
    cout << "  report                                   Auto-generate research_report.md\n";
    cout << "  drift_spectrum     <limit> <modulo>      E[log(T(n)/n)] drift spectrum analysis\n";
    cout << "  outlier_trajectory <number>              Analyze trajectory and v2 transitions\n";
    cout << "  theorem_check      <max_k>               Analytically test symbolic families\n";
    cout << "  v2_markov          <limit>               Global Markov transition matrix P(v2|v2)\n";
    cout << "  drift_law          <limit>               Test S(n) ≈ A + B*(log(n)/|mu_n|)\n";
    cout << "  drift_convergence  <limit>               Test if mu_k -> mu_infty as k increases\n";
    cout << "  finite_size_fit    <file.csv> [N]        LOOCV fit mu(N) = a + b/logN + c/logN^2\n";
    cout << "  audit              <md_file> <csv>       Audit blind predictions vs reality\n";
    cout << "  k_convergence      <file> <start_depth>  Trace k(depth) stability\n";
    cout << "  all                <limit>               Run all core modules sequentially\n";
    cout << "========================================================\n";
}

int main(int argc, char* argv[]) {
    ios::sync_with_stdio(false);
    cin.tie(NULL);

    DataExporter::init_directories();

    if (argc < 2) {
        print_help();
        return 0;
    }

    string module = argv[1];
    unsigned long long limit = 1000000;

    if (argc > 2 && module != "report" && module != "k_convergence" && module != "finite_size_fit" && module != "audit" && module != "asymptotic_law" && module != "residuals" && module != "oscillation_test" && module != "stability" && module != "influence" && module != "endpoint_test" && module != "bootstrap") {
        try {
            limit = stoull(argv[2]);
        } catch (...) {
            cerr << "[ERROR] Invalid numeric limit provided.\n";
            return 1;
        }
    }

    if (module == "benchmark") {
        CollatzMultiThread mt(12);
        auto start = high_resolution_clock::now();
        auto res = mt.find_longest_chain(limit);
        auto duration = duration_cast<milliseconds>(high_resolution_clock::now() - start).count();
        cout << "Longest Start: " << res.starting_number << " | Steps: " << res.steps << " | Time: " << duration << "ms\n";
    } 
    else if (module == "tree") {
        ReverseTreeExplorer::analyze(static_cast<int>(limit));
    } 
    else if (module == "oddtoodd") {
        OddToOddAnalyzer::analyze(limit);
    } 
    else if (module == "residue") {
        unsigned long long modulo = (argc > 3) ? stoull(argv[3]) : 64;
        ResidueAnalyzer::analyze(limit, modulo);
    } 
    else if (module == "binary") {
        unsigned long long modulo = (argc > 3) ? stoull(argv[3]) : 256;
        BinaryPatternAnalyzer::analyze(limit, modulo);
    } 
    else if (module == "near_cex") {
        NearCounterexampleDetector::analyze(limit, 100);
    } 
    else if (module == "graph") {
        GraphAnalyzer::analyze(limit);
    } 
    else if (module == "stats") {
        StatisticalAnalyzer::analyze(limit);
    } 
    else if (module == "growth") {
        int start_depth = (argc > 2) ? stoi(argv[2]) : 30;
        int end_depth = (argc > 3) ? stoi(argv[3]) : 70;
        string file = (argc > 4) ? argv[4] : "data/csv/reverse_tree_70.csv";
        GrowthEstimator::analyze(file, start_depth, end_depth);
    } 
    else if (module == "predict") {
        DifficultyPredictor::analyze(limit);
    }
    else if (module == "outliers") {
        int top_k = (argc > 3) ? stoi(argv[3]) : 100;
        OutlierEngine::analyze(limit, top_k);
    }
    else if (module == "residue_evolution") {
        unsigned long long mod_end  = (argc > 3) ? stoull(argv[3]) : 1024;
        unsigned long long ev_limit = (argc > 4) ? stoull(argv[4]) : 10000000;
        ResidueEvolutionAnalyzer::analyze(limit, mod_end, ev_limit);
    }
    else if (module == "importance") {
        FeatureImportanceAnalyzer::analyze(limit);
    }
    else if (module == "heatmap") {
        unsigned long long hm_limit = (argc > 3) ? stoull(argv[3]) : 10000000;
        HeatmapGenerator::analyze(limit, hm_limit);
    }
    else if (module == "advanced_binary") {
        unsigned long long modulo = (argc > 3) ? stoull(argv[3]) : 1024;
        AdvancedBinaryAnalyzer::analyze(limit, modulo);
    }
    else if (module == "report") {
        ReportGenerator::generate();
    }
    else if (module == "drift_spectrum") {
        unsigned long long modulo = (argc > 3) ? stoull(argv[3]) : 1024;
        OddToOddDriftSpectrum::analyze(limit, modulo);
    }
    else if (module == "k_convergence") {
        string file = (argc > 2) ? argv[2] : "data/csv/reverse_tree_100.csv";
        int start_depth = (argc > 3) ? stoi(argv[3]) : 30;
        GrowthConvergenceAnalyzer::analyze(file, start_depth);
    }
    else if (module == "outlier_trajectory") {
        OutlierTrajectoryAnalyzer::analyze(limit);
    }
    else if (module == "theorem_check") {
        int max_k = (argc > 2) ? stoi(argv[2]) : 60;
        TheoremCheckAnalyzer::analyze(max_k);
    }
    else if (module == "v2_markov") {
        V2MarkovAnalyzer::analyze(limit);
    }
    else if (module == "drift_law") {
        DriftLawAnalyzer::analyze(limit);
    }
    else if (module == "drift_convergence") {
        DriftConvergenceAnalyzer::analyze(limit);
    }
    else if (module == "finite_size_fit") {
        string file = (argc > 2) ? argv[2] : "data/csv/drift_convergence_summary.csv";
        double predict_N = 0.0;
        if (argc > 3) {
            try {
                predict_N = stod(argv[3]);
            } catch (...) {
                cerr << "[ERROR] Invalid numeric prediction limit provided.\n";
                return 1;
            }
        }
        FiniteSizeFitAnalyzer::analyze(file, predict_N);
    }
    else if (module == "audit") {
        string md_file = "data/predictions/blind_predictions.md";
        string csv_file = "data/csv/drift_scaling.csv";
        
        if (argc > 3) {
            string subcmd = argv[2];
            if (subcmd == "add" && argc > 4) {
                unsigned long long n = stoull(argv[3]);
                double pred = stod(argv[4]);
                double mae = (argc > 5) ? stod(argv[5]) : 0.0;
                PredictionAuditor::add_prediction(md_file, n, pred, mae);
                return 0;
            } else if (subcmd == "verify" && argc > 4) {
                unsigned long long n = stoull(argv[3]);
                double actual = stod(argv[4]);
                PredictionAuditor::verify_prediction(md_file, csv_file, n, actual);
                return 0;
            }
        }
        PredictionAuditor::analyze(md_file, csv_file);
    }
    else if (module == "asymptotic_law") {
        string file = (argc > 2) ? argv[2] : "data/csv/drift_scaling.csv";
        AsymptoticLawExplorer::analyze(file);
    }
    else if (module == "residuals") {
        string file = (argc > 2) ? argv[2] : "data/csv/drift_scaling.csv";
        ResidualStructureAnalyzer::analyze(file);
    }
    else if (module == "oscillation_test") {
        string file = (argc > 2) ? argv[2] : "data/csv/drift_scaling.csv";
        OscillationSignificanceAnalyzer::analyze(file);
    }
    else if (module == "stability") {
        string file = (argc > 2) ? argv[2] : "data/csv/drift_scaling.csv";
        StabilityAnalyzer::analyze(file);
    }
    else if (module == "influence") {
        string file = (argc > 2) ? argv[2] : "data/csv/drift_scaling.csv";
        InfluenceAnalyzer::analyze(file);
    }
    else if (module == "endpoint_test") {
        string file = (argc > 2) ? argv[2] : "data/csv/drift_scaling.csv";
        EndpointSensitivityAnalyzer::analyze(file);
    }
    else if (module == "bootstrap") {
        string file = (argc > 2) ? argv[2] : "data/csv/drift_scaling.csv";
        BootstrapConfidenceEngine::analyze(file);
    }
    else if (module == "sieve_verify") {
        int explicit_k = (argc > 2) ? stoi(argv[2]) : 20;
        uint64_t cycle_N0 = (argc > 3) ? stoull(argv[3]) : 50000000000ULL;
        TwoAdicSieveVerifier::analyze(explicit_k, cycle_N0);
    }
    else if (module == "fast_drift") {
        uint32_t cache_bits = (argc > 3) ? static_cast<uint32_t>(stoul(argv[3])) : 26u;
        int threads = (argc > 4) ? stoi(argv[4]) : 0;
        FastDriftResearchModule::analyze(limit, cache_bits, threads);
    }
    else if (module == "fast_drift_segment") {
        uint64_t end_lim = (argc > 3) ? stoull(argv[3]) : (limit + 1000000ULL);
        uint32_t cache_bits = (argc > 4) ? static_cast<uint32_t>(stoul(argv[4])) : 28u;
        int threads = (argc > 5) ? stoi(argv[5]) : 0;
        FastDriftResearchModule::analyze_segment(limit, end_lim, cache_bits, threads);
    }
    else if (module == "record_sieve") {
        int sieve_k = (argc > 3) ? stoi(argv[3]) : 22;
        int threads = (argc > 4) ? stoi(argv[4]) : 0;
        RecordSieveAnalyzer::analyze(limit, sieve_k, threads);
    }
    else if (module == "generalized_phase") {
        GeneralizedCollatzAnalyzer::analyze(limit);
    }
    else if (module == "drift_cumulants") {
        uint32_t cache_bits = (argc > 3) ? static_cast<uint32_t>(stoul(argv[3])) : 26u;
        int threads = (argc > 4) ? stoi(argv[4]) : 0;
        DriftCumulantAnalyzer::analyze(limit, cache_bits, threads);
    }
    else if (module == "transfer_spectrum") {
        ThreeAdicTransferAnalyzer::analyze(limit);
    }
    else if (module == "glide_sieve") {
        int sieve_k = (argc > 3) ? stoi(argv[3]) : 24;
        int threads = (argc > 4) ? stoi(argv[4]) : 0;
        GlideSieveAnalyzer::analyze(limit, sieve_k, threads);
    }
    else if (module == "large_dev") {
        uint32_t cache_bits = (argc > 3) ? static_cast<uint32_t>(stoul(argv[3])) : 26u;
        LargeDeviationAnalyzer::analyze(limit, cache_bits);
    }
    else if (module == "coalescence") {
        int max_k = (argc > 3) ? stoi(argv[3]) : 20;
        CoalescenceAnalyzer::analyze(limit, max_k);
    }
    else if (module == "crt_adic") {
        CRTAdicCouplingAnalyzer::analyze(limit);
    }
    else if (module == "cycle_diophantine") {
        DiophantineCycleProver::analyze();
    }
    else if (module == "glide_sieve_segment") {
        uint64_t end_lim = (argc > 3) ? stoull(argv[3]) : (limit + 1000000ULL);
        uint32_t floor_comp = (argc > 4) ? static_cast<uint32_t>(stoul(argv[4])) : 547u;
        int sieve_k = (argc > 5) ? stoi(argv[5]) : 24;
        int threads = (argc > 6) ? stoi(argv[6]) : 0;
        GlideSieveAnalyzer::analyze_segment(limit, end_lim, floor_comp, sieve_k, threads);
    }
    else if (module == "all") {
        std::cout << "Running the 7 Core Research Paper Modules at limit: " << limit << "\n\n";
        DriftLawAnalyzer::analyze(limit);
        OddToOddDriftSpectrum::analyze(limit, 1024);
        DriftConvergenceAnalyzer::analyze(limit);
        V2MarkovAnalyzer::analyze(limit);
        ResidueAnalyzer::analyze(limit, 64);
        ResidueEvolutionAnalyzer::analyze(64, 4096, limit);
        ReverseTreeExplorer::analyze(30);
    } 
    else {
        print_help();
    }

    return 0;
}
