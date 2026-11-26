/* Registration of duckvep_vep_cache_transcripts, the VEP cache transcript scan. */
#ifndef DUCKVEP_VEP_CACHE_H
#define DUCKVEP_VEP_CACHE_H

#include <stdbool.h>

#include "duckdb_extension.h"

bool duckvep_register_vep_cache(duckdb_connection connection);

#endif
