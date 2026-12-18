"""Compare conditional de Sitter echo budgets on the original matched clock sample."""
import json
from math import acosh, cosh, exp, expm1, isclose, log, log1p

from .law import HERE


def limits(gamma, gap=1.):
    if gamma<=0 or gap<=0:
        raise ValueError('positive expansion and later send required')
    b = exp(-gamma*gap)
    tail = log1p(-b) if b<.5 else log(-expm1(-gamma*gap))
    return dict(gamma=gamma,remaining=b,first_range_limit=b/2,
                first_flight_limit=-tail/gamma,
                static_rate_13=1/cosh(13*gamma))


def run():
    clock = json.loads((HERE/'modular_clock.json').read_bytes())
    traces = json.loads((HERE/'relativistic_clock.json').read_bytes())
    echo = traces['all']['echo']
    gamma = clock['L1']['best']['log_delay_scale']
    if not isclose(traces['frozen'],clock['L1']['best']['phase'],abs_tol=1.e-10):
        raise ValueError('different clock calibration')
    example = traces['individual']['L2-6093']['example_lag']
    (s,_,t),(u,_,v) = example['matches']
    if t-s!=v-u or u<=s:
        raise ValueError('different echo example')
    a,b = exp(-gamma*(t-s)),exp(-gamma*(u-s))
    bound = acosh(1/echo['lower_at_13'])/13
    d = b*(1-a)/4
    return dict(matched=limits(gamma),l1_low=limits(clock['L1']['outer'][0][0]['log_delay_scale']),
                noncentral_traces=sum(echo['per_hop'][1:]),example=example,
                static_gamma_ceiling=bound,fraction=bound/gamma,
                waiting_control=dict(range_at_first_send=d,first_spare=(1-a)-2*d,
                                     second_spare=b*(1-a)-2*d,second_end=b*a))


if __name__=='__main__':
    results = run()
    (HERE/'echo_budget.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    print(results)
