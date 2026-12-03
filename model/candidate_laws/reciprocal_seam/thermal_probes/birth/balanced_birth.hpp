// Local instrument branch inside the authenticated primary and terminal kernels.
// A matched strict formation prepares both weak components, preserving total Q.
static Id target_active, target_held;
static int requested_active, launch_active, launch_held, force_zz;
static unsigned formed_count, later_active_contacts, later_held_contacts;

extern "C" void configure_birth(Id active, Id held, int z, int zz) {
    target_active = active;
    target_held = held;
    requested_active = z;
    force_zz = zz;
    launch_active = -1;
    launch_held = -1;
    formed_count = 0;
    later_active_contacts = 0;
    later_held_contacts = 0;
}

static bool target_pair(Id a, Id b) {
    return (a == target_active && b == target_held) || (b == target_active && a == target_held);
}

static void witness_birth(Id a, Id b) {
    if (!target_pair(a, b)) return;
    ++formed_count;
    if (requested_active >= 0) {
        launch_active = requested_active;
        launch_held = 1 - requested_active;
    }
}

static void witness_later(Id a, Id b, unsigned status) {
    if (!formed_count || target_pair(a, b) || status == 3) return;
    if (a == target_active || b == target_active) ++later_active_contacts;
    if (a == target_held || b == target_held) ++later_held_contacts;
}

extern "C" void read_birth(unsigned* out) {
    out[0] = formed_count;
    out[1] = later_active_contacts;
    out[2] = later_held_contacts;
}
