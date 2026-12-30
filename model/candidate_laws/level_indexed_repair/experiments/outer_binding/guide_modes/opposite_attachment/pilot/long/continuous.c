/* This driver grants funds and chooses service permissions. Every job writes
   the ordinary issue and matching receipt through the native payment routine. */
#include "service.c"

int campaign(Bank *b, int sink, int bea, int width, const uint8_t *workers,
             int source, int buyer, int motor, int waits, int shots, int budget,
             int *hits, int hit_cap) {
    const int32_t motor_funding[2] = {-motor-1, budget};
    const int32_t source_funding[2] = {-source-1, 1};
    if (waits >= 0 && mounted(b,sink,bea,width,motor_funding,2)) return -1;
    int seen = 0;
    for (int shot = 0; shot < shots; shot++) {
        for (int j=0; j<3*waits; j++) {
            if (mounted(b,sink,bea,width,&motor,1)) return -2;
        }
        if (mounted(b,sink,bea,width,source_funding,2)) return -3;
        int payer = source;
        while (workers[payer]) {
            if (waits>=0 && mounted(b,sink,bea,width,&motor,1)) return -4;
            int payee = b->near[3*payer+b->hand[payer]];
            if (mounted(b,sink,bea,width,&payer,1)) return -5;
            payer = payee;
        }
        if (payer==buyer) {
            if (seen>=hit_cap) return -6;
            hits[seen++]=shot;
        }
    }
    /* Finish a full motor turn so 195 also hears the mark after the last hit. */
    if (waits >= 0) {
        for (int j=0; j<3; j++) if (mounted(b,sink,bea,width,&motor,1)) return -7;
    }
    return seen;
}
