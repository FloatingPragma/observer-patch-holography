// Exercise the released service on one mutually granted physical gateway.
#define main archived_replay_main
#include "../replay/joined_run.cpp"
#undef main

extern "C" void probe_contact(u64 seed, u8 left, u8 right, unsigned phase, u8 *observed) {
    // Both external neighbours in slot zero, the other slots outside the pair.
    const u32 peers[] = {1, outside, outside, 0, outside, outside};
    const u8 slots[] = {0, 0, 0, 0, 0, 0};
    const u8 colours[] = {0, 1, 2, 0, 1, 2};
    std::array<u8, 2 * row_width> rows;
    rows.fill(255);
    Run run{2, seed, peers, slots, colours, colours, nullptr, nullptr, rows.data(),
            {left, right}, {0, 0}};
    // phase 0: primary. phase 1/2: repeat with prior quiet/strict receipt.
    if (phase != 0) {
        run.r(0)[3] = code(phase == 2 ? 0 : 1, phase - 1, phase == 2, 0);
        run.r(1)[3] = code(phase == 2 ? 2 : 1, phase - 1, phase != 2, 0);
    }
    run.service(0, phase != 0);
    observed[0] = run.r(0)[phase == 0 ? 3 : 6];
    observed[1] = run.r(1)[phase == 0 ? 3 : 6];
    // finish only records the current stocks. Read both before and after flight.
    run.finish();
    for (unsigned end = 0; end < 2; ++end) {
        observed[2 + 2 * end] = run.r(end)[15];
        observed[3 + 2 * end] = run.r(end)[16];
    }
    run.fly(0, 9);
    run.finish();
    for (unsigned end = 0; end < 2; ++end) {
        observed[6 + end] = run.r(end)[9];
        observed[8 + 2 * end] = run.r(end)[15];
        observed[9 + 2 * end] = run.r(end)[16];
    }
}
