#[allow(dead_code)]
mod engine;
mod ensemble;
use engine::Engine;
use ensemble::Ensemble;
use std::cell::RefCell;

thread_local! { static MODEL: RefCell<Engine> = RefCell::new(Engine::default()); }
thread_local! { static MANY: RefCell<Option<Ensemble>> = RefCell::new(None); }
const INVALID: i32 = -2;

fn size<T: TryInto<i32>>(v: T) -> i32 {
    v.try_into().unwrap_or(INVALID)
}

#[no_mangle]
pub extern "C" fn abi_version() -> i32 {
    1
}
#[no_mangle]
pub extern "C" fn reset_graph(nodes: i32) -> i32 {
    match Engine::new(nodes as usize) {
        Ok(model) => {
            MODEL.with(|m| *m.borrow_mut() = model);
            MANY.with(|m| *m.borrow_mut() = None);
            0
        }
        Err(_) => INVALID,
    }
}
#[no_mangle]
pub extern "C" fn add_edge(a: i32, b: i32) -> i32 {
    MODEL.with(|m| {
        m.borrow_mut()
            .add_edge(a as usize, b as usize)
            .map(size)
            .unwrap_or(INVALID)
    })
}
#[no_mangle]
pub extern "C" fn path_push(node: i32) -> i32 {
    MODEL.with(|m| {
        m.borrow_mut()
            .path_push(node as usize)
            .map(|_| 0)
            .unwrap_or(INVALID)
    })
}
#[no_mangle]
pub extern "C" fn select_protocol(mode: i32, holds: i32) -> i32 {
    MODEL.with(|m| {
        m.borrow_mut()
            .select_protocol(mode as usize, holds as usize)
            .map(size)
            .unwrap_or(INVALID)
    })
}
#[no_mangle]
pub extern "C" fn restart() -> i32 {
    MODEL.with(|m| m.borrow_mut().restart());
    0
}
#[no_mangle]
pub extern "C" fn step() -> i32 {
    MODEL.with(|m| m.borrow_mut().step().unwrap_or(-1))
}
#[no_mangle]
pub extern "C" fn flip_edge(edge: i32) -> i32 {
    MODEL.with(|m| m.borrow_mut().flip_edge(edge as usize).unwrap_or(INVALID))
}
#[no_mangle]
pub extern "C" fn hold() -> i32 {
    MODEL.with(|m| m.borrow_mut().hold())
}
#[no_mangle]
pub extern "C" fn q(node: i32) -> i32 {
    MODEL.with(|m| {
        m.borrow()
            .q(node as usize)
            .map(i32::from)
            .unwrap_or(INVALID)
    })
}
#[no_mangle]
pub extern "C" fn edge_active(edge: i32) -> i32 {
    MODEL.with(|m| {
        m.borrow()
            .active(edge as usize)
            .map(i32::from)
            .unwrap_or(INVALID)
    })
}
#[no_mangle]
pub extern "C" fn region_clear() -> i32 {
    MODEL.with(|m| m.borrow_mut().region_clear());
    0
}
#[no_mangle]
pub extern "C" fn region_set(node: i32, inside: i32) -> i32 {
    if inside != 0 && inside != 1 {
        return INVALID;
    }
    MODEL.with(|m| {
        m.borrow_mut()
            .region_set(node as usize, inside == 1)
            .map(|_| 0)
            .unwrap_or(INVALID)
    })
}
#[no_mangle]
pub extern "C" fn event_edge() -> i32 {
    MODEL.with(|m| m.borrow().event_edge().map(size).unwrap_or(-1))
}
#[no_mangle]
pub extern "C" fn event_kind() -> i32 {
    MODEL.with(|m| m.borrow().event_kind())
}
#[no_mangle]
pub extern "C" fn step_no() -> i32 {
    MODEL.with(|m| size(m.borrow().step_no()))
}
#[no_mangle]
pub extern "C" fn step_count() -> i32 {
    MODEL.with(|m| size(m.borrow().step_count()))
}
#[no_mangle]
pub extern "C" fn odd_count() -> i32 {
    MODEL.with(|m| size(m.borrow().odd_count()))
}
#[no_mangle]
pub extern "C" fn enclosed_count() -> i32 {
    MODEL.with(|m| size(m.borrow().enclosed_count()))
}
#[no_mangle]
pub extern "C" fn enclosed_parity() -> i32 {
    enclosed_count() & 1
}
#[no_mangle]
pub extern "C" fn cut_count() -> i32 {
    MODEL.with(|m| size(m.borrow().cut_count()))
}
#[no_mangle]
pub extern "C" fn cut_parity() -> i32 {
    cut_count() & 1
}
#[no_mangle]
pub extern "C" fn flip_count() -> i32 {
    MODEL.with(|m| size(m.borrow().flip_count()))
}
#[no_mangle]
pub extern "C" fn native_service_kind(a: i32, b: i32, enrolled: i32) -> i32 {
    engine::native_service(a, b, enrolled)
        .map(|(kind, _, _)| kind)
        .unwrap_or(INVALID)
}
#[no_mangle]
pub extern "C" fn native_service_after(a: i32, b: i32, enrolled: i32, side: i32) -> i32 {
    engine::native_service(a, b, enrolled)
        .and_then(|(_, l, r)| match side {
            0 => Some(l),
            1 => Some(r),
            _ => None,
        })
        .unwrap_or(INVALID)
}
#[no_mangle]
pub extern "C" fn native_pair_quarters(
    mode: i32,
    pair: i32,
    left: i32,
    right: i32,
    outcome: i32,
) -> i32 {
    engine::native_pair_quarters(mode, pair, left, right, outcome).unwrap_or(INVALID)
}
#[no_mangle]
pub extern "C" fn ensemble_init(mode: i32, seed: i32, pairs: i32) -> i32 {
    match MODEL.with(|g| Ensemble::new(&g.borrow(), mode as usize, seed as u32, pairs as usize)) {
        Ok(e) => {
            MANY.with(|m| *m.borrow_mut() = Some(e));
            0
        }
        Err(_) => INVALID,
    }
}
#[no_mangle]
pub extern "C" fn ensemble_step() -> i32 {
    MANY.with(|m| {
        m.borrow_mut()
            .as_mut()
            .map(|e| size(e.step()))
            .unwrap_or(INVALID)
    })
}
fn stat(reader: impl FnOnce(&Ensemble) -> i32) -> i32 {
    MANY.with(|m| m.borrow().as_ref().map(reader).unwrap_or(INVALID))
}
#[no_mangle]
pub extern "C" fn ensemble_sweep() -> i32 {
    stat(|e| size(e.sweep))
}
#[no_mangle]
pub extern "C" fn ensemble_pairs() -> i32 {
    stat(|e| size(e.pairs))
}
#[no_mangle]
pub extern "C" fn ensemble_net_charge() -> i32 {
    stat(|e| e.net_charge())
}
#[no_mangle]
pub extern "C" fn ensemble_count() -> i32 {
    stat(|e| size(e.count()))
}
#[no_mangle]
pub extern "C" fn ensemble_attempts() -> i32 {
    stat(|e| size(e.attempts))
}
#[no_mangle]
pub extern "C" fn ensemble_accepted() -> i32 {
    stat(|e| size(e.accepted))
}
#[no_mangle]
pub extern "C" fn ensemble_idle() -> i32 {
    stat(|e| size(e.idle))
}
#[no_mangle]
pub extern "C" fn ensemble_blocked() -> i32 {
    stat(|e| size(e.blocked))
}
#[no_mangle]
pub extern "C" fn ensemble_rejected() -> i32 {
    stat(|e| size(e.rejected))
}
#[no_mangle]
pub extern "C" fn ensemble_last_from() -> i32 {
    stat(|e| e.last_from.map(size).unwrap_or(-1))
}
#[no_mangle]
pub extern "C" fn ensemble_last_to() -> i32 {
    stat(|e| e.last_to.map(size).unwrap_or(-1))
}
#[no_mangle]
pub extern "C" fn ensemble_last_status() -> i32 {
    stat(|e| e.last_status)
}
#[no_mangle]
pub extern "C" fn ensemble_cell(i: i32) -> i32 {
    stat(|e| e.cells.get(i as usize).copied().unwrap_or(INVALID))
}
#[no_mangle]
pub extern "C" fn ensemble_potential(i: i32) -> f64 {
    MANY.with(|m| {
        m.borrow()
            .as_ref()
            .and_then(|e| e.potential.get(i as usize).copied())
            .unwrap_or(f64::NAN)
    })
}
#[no_mangle]
pub extern "C" fn ensemble_energy() -> f64 {
    MANY.with(|m| {
        m.borrow()
            .as_ref()
            .map(Ensemble::energy)
            .unwrap_or(f64::NAN)
    })
}
#[no_mangle]
pub extern "C" fn ensemble_residual() -> f64 {
    MANY.with(|m| {
        m.borrow()
            .as_ref()
            .map(Ensemble::residual)
            .unwrap_or(f64::NAN)
    })
}
