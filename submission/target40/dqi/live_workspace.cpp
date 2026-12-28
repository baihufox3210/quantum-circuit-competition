// Analyze canonical KMX emitted by kickmix for an already register-validated DQI circuit.
// Count a workspace wire from first touch up to and including an unconditional reset.
// Conditional operations may touch a wire but may not release it. All S wires stay pinned.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
using namespace std;

struct Wire { bool pinned = false, live = false; };
struct Bin { int peak = 0; uint64_t toffoli = 0, at_peak = 0; };

int main(int argc, char **argv) {
    if (argc != 3) {
        cerr << "Usage: live_workspace NUM_QUBITS NUM_OPS < input.kmx\n";
        return 2;
    }
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int width = stoi(argv[1]);
    const uint64_t ops = stoull(argv[2]);
    vector<Wire> wires(width);
    vector<uint64_t> histogram(width + 1);
    vector<Bin> bins(10);
    int pinned = 0, depth = 0, live = 0, peak = 0;
    uint64_t index = 0, first_peak = 0, resets = 0, conditional_resets = 0, toffoli = 0;
    string line;
    while (getline(cin, line)) {
        string_view s(line);
        auto gate = s.substr(0, s.find(' '));
        if (gate == "REGISTER" || gate == "INFO_TAG") continue;
        bool reg = gate == "APPEND_TO_REGISTER";
        if (reg && index) throw runtime_error("expected register declarations first");
        if (!reg && index >= ops) throw runtime_error("too many operations");
        if (gate == "PUSH_CONDITION") ++depth;
        if (gate == "POP_CONDITION" && --depth < 0) throw runtime_error("unbalanced POP");
        int last = -1;
        for (size_t p = s.find(" q"); p != string_view::npos; p = s.find(" q", p)) {
            p += 2;
            if (p == s.size() || s[p] < '0' || s[p] > '9') throw runtime_error("bad qubit");
            unsigned q = 0;
            while (p < s.size() && s[p] >= '0' && s[p] <= '9') q = 10*q + s[p++] - '0';
            Wire &w = wires.at(q);
            if (reg) {
                if (w.pinned) throw runtime_error("overlapping input wires");
                w.pinned = true;
                ++pinned;
            } else if (!w.pinned && !w.live) {
                w.live = true;
                ++live;
            }
            last = q;
        }
        if (reg) continue;
        auto &bin = bins.at(index * bins.size() / ops);
        if (gate == "CCX" || gate == "CCZ" || gate == "CSWAP") {
            ++toffoli;
            ++bin.toffoli;
        }
        if (peak < live) { peak = live; first_peak = index; }
        if (bin.peak < live) { bin.peak = live; bin.at_peak = index; }
        ++histogram[live];
        if (gate == "R" || gate == "HMR") {
            auto &w = wires.at(last);
            if (depth || s.find(" if ") != string_view::npos) ++conditional_resets;
            else if (!w.pinned) { w.live = false; --live; ++resets; }
        }
        ++index;
    }
    if (index != ops || depth || pinned != 70*12) throw runtime_error("unexpected DQI layout or length");
    cout << "{\n  \"num_ops\": " << index << ",\n  \"num_qubits\": " << width
         << ",\n  \"syndrome_qubits\": " << pinned << ",\n  \"workspace_peak\": " << peak
         << ",\n  \"first_peak_op\": " << first_peak << ",\n  \"operations_at_peak\": " << histogram[peak]
         << ",\n  \"workspace_releases\": " << resets << ",\n  \"conditional_resets_ignored\": " << conditional_resets
         << ",\n  \"static_toffoli_like\": " << toffoli
         << ",\n  \"qubits_saved_by_reset_reallocation\": " << width-pinned-peak
         << ",\n  \"operation_deciles\": [";
    for (const auto &b : bins)
        cout << (&b == &bins.front() ? "\n" : ",\n") << "    {\"workspace_peak\": " << b.peak
             << ", \"first_peak_op\": " << b.at_peak << ", \"static_toffoli_like\": " << b.toffoli << "}";
    cout << "\n  ]\n}\n";
}
