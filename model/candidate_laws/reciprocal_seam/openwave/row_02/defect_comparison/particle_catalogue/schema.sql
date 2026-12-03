PRAGMA application_id = 1330661456;
PRAGMA user_version = 1;

CREATE TABLE boards (
    board TEXT PRIMARY KEY, level INTEGER NOT NULL, address_base TEXT NOT NULL,
    domain TEXT NOT NULL, reporting_owners INTEGER NOT NULL, excluded_truncated INTEGER NOT NULL,
    expected_footprints INTEGER NOT NULL, expected_seams INTEGER NOT NULL,
    expected_receipts INTEGER NOT NULL
) WITHOUT ROWID;

CREATE TABLE provenance (
    name TEXT PRIMARY KEY, source TEXT NOT NULL, sha256 TEXT NOT NULL
) WITHOUT ROWID;

CREATE TABLE classes (
    class_id INTEGER PRIMARY KEY, native_shape TEXT NOT NULL, seams INTEGER NOT NULL,
    faces INTEGER NOT NULL, signature_json TEXT NOT NULL
);

CREATE TABLE class_counts (
    board TEXT NOT NULL REFERENCES boards(board), class_id INTEGER NOT NULL REFERENCES classes(class_id),
    footprints INTEGER NOT NULL, information_bits REAL NOT NULL,
    PRIMARY KEY (board, class_id)
) WITHOUT ROWID;

CREATE TABLE footprints (
    board TEXT NOT NULL REFERENCES boards(board), component_id INTEGER NOT NULL,
    shape TEXT NOT NULL, edges INTEGER NOT NULL, faces INTEGER NOT NULL, nonzero_faces INTEGER NOT NULL,
    curl_sum INTEGER NOT NULL, absolute_curl_half INTEGER NOT NULL, squared_curl_half INTEGER NOT NULL,
    third_receipts INTEGER NOT NULL, lower_z INTEGER NOT NULL, upper_z INTEGER NOT NULL,
    readout_group TEXT NOT NULL, archived_code_q TEXT, matched_meter_preparation TEXT,
    meter_lower_Q REAL, meter_lower_95_low REAL, meter_lower_95_high REAL,
    meter_upper_Q REAL, meter_upper_95_low REAL, meter_upper_95_high REAL,
    weak_angular_assay TEXT, physical_spin TEXT, code_colour_on_weak_half TEXT,
    colour_meter TEXT, triplet_upper_lower_branch REAL, triplet_upper_upper_branch REAL,
    physical_colour TEXT, candidate_interpretation TEXT NOT NULL,
    positive_marked_seams INTEGER NOT NULL, site_work_gaps INTEGER NOT NULL, bond_work_half_gaps INTEGER NOT NULL,
    endpoint_load_entropy_change_nats REAL NOT NULL, ordered_seam_load_entropy_change_nats REAL NOT NULL,
    empirical_signed_entropy_nats REAL,
    class_id INTEGER NOT NULL, information_bits REAL NOT NULL,
    anchor_offset INTEGER NOT NULL, x INTEGER, y INTEGER, z INTEGER,
    tested_deliveries INTEGER NOT NULL DEFAULT 0, topology_status TEXT NOT NULL DEFAULT 'no_delivery',
    PRIMARY KEY (board, component_id), FOREIGN KEY (board, class_id) REFERENCES class_counts(board, class_id)
) WITHOUT ROWID;

CREATE TABLE seams (
    board TEXT NOT NULL, component_id INTEGER NOT NULL, first_offset INTEGER NOT NULL, first_slot INTEGER NOT NULL,
    second_offset INTEGER NOT NULL, second_slot INTEGER NOT NULL, seam_sign INTEGER NOT NULL,
    left_face_id INTEGER NOT NULL, left_curl INTEGER NOT NULL, right_face_id INTEGER NOT NULL, right_curl INTEGER NOT NULL,
    formation_rank INTEGER NOT NULL, bond_work_half_gaps INTEGER NOT NULL,
    first_later_quiet_contacts INTEGER NOT NULL, second_later_quiet_contacts INTEGER NOT NULL,
    PRIMARY KEY (board, component_id, first_offset, first_slot),
    FOREIGN KEY (board, component_id) REFERENCES footprints(board, component_id)
) WITHOUT ROWID;

CREATE TABLE faces (
    board TEXT NOT NULL, component_id INTEGER NOT NULL, face_id INTEGER NOT NULL, curl INTEGER NOT NULL,
    PRIMARY KEY (board, component_id, face_id), FOREIGN KEY (board, component_id) REFERENCES footprints(board, component_id)
) WITHOUT ROWID;

CREATE TABLE deliveries (
    board TEXT NOT NULL, component_id INTEGER NOT NULL, source_offset INTEGER NOT NULL,
    partner_offset INTEGER NOT NULL, receiver_offset INTEGER NOT NULL, source_seam_slot INTEGER NOT NULL,
    source_route_slot INTEGER NOT NULL, receiver_slot INTEGER NOT NULL, seam_sign INTEGER NOT NULL,
    chart INTEGER NOT NULL, trial INTEGER NOT NULL, active_axis TEXT NOT NULL, partner_axis TEXT NOT NULL,
    raw_active INTEGER NOT NULL, raw_partner INTEGER NOT NULL, corrected_active INTEGER NOT NULL,
    corrected_partner INTEGER NOT NULL, incoming_byte INTEGER NOT NULL,
    PRIMARY KEY (board, component_id, receiver_offset), UNIQUE (board, receiver_offset),
    FOREIGN KEY (board, component_id) REFERENCES footprints(board, component_id)
) WITHOUT ROWID;

CREATE TABLE transport (
    board TEXT NOT NULL, component_id INTEGER NOT NULL, source_offset INTEGER NOT NULL,
    partner_offset INTEGER NOT NULL, receiver_offset INTEGER NOT NULL,
    source_left_face INTEGER NOT NULL, source_left_curl INTEGER NOT NULL,
    source_right_face INTEGER NOT NULL, source_right_curl INTEGER NOT NULL,
    receiver_face_0 INTEGER, receiver_curl_0 INTEGER, receiver_face_1 INTEGER, receiver_curl_1 INTEGER,
    receiver_face_2 INTEGER, receiver_curl_2 INTEGER, covered_faces INTEGER NOT NULL,
    shared_nonzero_faces INTEGER, distinct_nonzero_faces INTEGER, matching_distinct_faces INTEGER,
    distinct_same_component_faces INTEGER, distinct_outside_component_faces INTEGER, matching_exact_distinct_faces INTEGER,
    outcome TEXT NOT NULL, source_star_sum INTEGER, receiver_star_sum INTEGER, star_comparison TEXT NOT NULL,
    PRIMARY KEY (board, component_id, receiver_offset),
    FOREIGN KEY (board, component_id, receiver_offset) REFERENCES deliveries(board, component_id, receiver_offset)
) WITHOUT ROWID;

CREATE TABLE metered_sources (
    board TEXT NOT NULL, component_id INTEGER NOT NULL, receiver_offset INTEGER NOT NULL,
    formation_rank INTEGER NOT NULL, inverse_readings_json TEXT NOT NULL,
    PRIMARY KEY (board, component_id, receiver_offset),
    FOREIGN KEY (board, component_id, receiver_offset) REFERENCES deliveries(board, component_id, receiver_offset)
) WITHOUT ROWID;

CREATE TABLE subsequent_contacts (
    board TEXT NOT NULL, component_id INTEGER NOT NULL, receiver_offset INTEGER NOT NULL,
    measured_end TEXT NOT NULL, service_rank INTEGER NOT NULL, peer_offset INTEGER NOT NULL,
    own_load INTEGER NOT NULL, peer_load INTEGER NOT NULL, strict_guard INTEGER NOT NULL,
    staged_coin_entropy_bits INTEGER NOT NULL, site_work_gaps INTEGER NOT NULL, bond_work_gaps INTEGER NOT NULL,
    PRIMARY KEY (board, component_id, receiver_offset, measured_end, service_rank),
    FOREIGN KEY (board, component_id, receiver_offset) REFERENCES metered_sources(board, component_id, receiver_offset)
) WITHOUT ROWID;

CREATE TABLE seam_dispositions (
    board TEXT NOT NULL, component_id INTEGER NOT NULL, source_offset INTEGER NOT NULL,
    partner_offset INTEGER NOT NULL, source_terminal_status INTEGER NOT NULL, partner_terminal_status INTEGER NOT NULL,
    disposition TEXT NOT NULL, receiver_offset INTEGER, receiver_slot INTEGER, incoming_byte INTEGER,
    PRIMARY KEY (board, source_offset), FOREIGN KEY (board, component_id) REFERENCES footprints(board, component_id)
) WITHOUT ROWID;

CREATE TABLE unlinked_formed_halves (
    board TEXT NOT NULL REFERENCES boards(board), station_offset INTEGER NOT NULL, partner_offset INTEGER NOT NULL,
    station_role TEXT NOT NULL, partner_in_core INTEGER NOT NULL, terminal_status INTEGER NOT NULL,
    disposition TEXT NOT NULL, receiver_offset INTEGER, receiver_slot INTEGER, incoming_byte INTEGER,
    x INTEGER NOT NULL, y INTEGER NOT NULL, z INTEGER NOT NULL, PRIMARY KEY (board, station_offset)
) WITHOUT ROWID;

CREATE TABLE supplemental_contours (
    board TEXT NOT NULL, source_offset INTEGER NOT NULL, partner_offset INTEGER NOT NULL, receiver_offset INTEGER NOT NULL,
    source_left_face INTEGER, source_left_curl INTEGER, source_right_face INTEGER, source_right_curl INTEGER,
    receiver_face_0 INTEGER, receiver_curl_0 INTEGER, receiver_face_1 INTEGER, receiver_curl_1 INTEGER,
    receiver_face_2 INTEGER, receiver_curl_2 INTEGER, forming_faces_covered INTEGER NOT NULL, covered_faces INTEGER NOT NULL,
    outcome TEXT NOT NULL, source_star_sum INTEGER, receiver_star_sum INTEGER, star_comparison TEXT NOT NULL,
    PRIMARY KEY (board, source_offset),
    FOREIGN KEY (board, source_offset) REFERENCES unlinked_formed_halves(board, station_offset)
) WITHOUT ROWID;
