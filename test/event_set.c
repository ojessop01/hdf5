/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
 * Copyright by The HDF Group.                                               *
 * All rights reserved.                                                      *
 *                                                                           *
 * This file is part of HDF5.  The full HDF5 copyright notice, including     *
 * terms governing use, modification, and redistribution, is contained in    *
 * the LICENSE file, which can be found at the root of the source code       *
 * distribution tree, or in https://www.hdfgroup.org/licenses.               *
 * If you do not have access to either file, you may request a copy from     *
 * help@hdfgroup.org.                                                        *
 * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

/*
 * Purpose:    Tests event sets.
 */
#include "h5test.h"
#include "H5srcdir.h"

#define EVENT_SET_NUM_CONNECTOR_IDS 2

static const char *FILENAME[] = {"event_set_1", NULL};

static hid_t connector_ids_g[EVENT_SET_NUM_CONNECTOR_IDS];

herr_t               fake_wait_request_wait(void *req, uint64_t timeout, H5VL_request_status_t *status);
H5_ATTR_CONST herr_t fake_wait_request_free(void *req);

/* A VOL class struct that describes a VOL class with no
 * functionality, other than a wait that returns success.
 */
static const H5VL_class_t fake_wait_vol_g = {
    H5VL_VERSION,              /* VOL class struct version */
    ((H5VL_class_value_t)501), /* value        */
    "fake_wait",               /* name         */
    0,                         /* connector version */
    0,                         /* capability flags */
    NULL,                      /* initialize   */
    NULL,                      /* terminate    */
    {
        /* info_cls */
        (size_t)0, /* size    */
        NULL,      /* copy    */
        NULL,      /* compare */
        NULL,      /* free    */
        NULL,      /* to_str  */
        NULL,      /* from_str */
    },
    {
        /* wrap_cls */
        NULL, /* get_object   */
        NULL, /* get_wrap_ctx */
        NULL, /* wrap_object  */
        NULL, /* unwrap_object */
        NULL, /* free_wrap_ctx */
    },
    {
        /* attribute_cls */
        NULL, /* create       */
        NULL, /* open         */
        NULL, /* read         */
        NULL, /* write        */
        NULL, /* get          */
        NULL, /* specific     */
        NULL, /* optional     */
        NULL  /* close        */
    },
    {
        /* dataset_cls */
        NULL, /* create       */
        NULL, /* open         */
        NULL, /* read         */
        NULL, /* write        */
        NULL, /* get          */
        NULL, /* specific     */
        NULL, /* optional     */
        NULL  /* close        */
    },
    {
        /* datatype_cls */
        NULL, /* commit       */
        NULL, /* open         */
        NULL, /* get          */
        NULL, /* specific     */
        NULL, /* optional     */
        NULL  /* close        */
    },
    {
        /* file_cls */
        NULL, /* create       */
        NULL, /* open         */
        NULL, /* get          */
        NULL, /* specific     */
        NULL, /* optional     */
        NULL  /* close        */
    },
    {
        /* group_cls */
        NULL, /* create       */
        NULL, /* open         */
        NULL, /* get          */
        NULL, /* specific     */
        NULL, /* optional     */
        NULL  /* close        */
    },
    {
        /* link_cls */
        NULL, /* create       */
        NULL, /* copy         */
        NULL, /* move         */
        NULL, /* get          */
        NULL, /* specific     */
        NULL  /* optional     */
    },
    {
        /* object_cls */
        NULL, /* open         */
        NULL, /* copy         */
        NULL, /* get          */
        NULL, /* specific     */
        NULL  /* optional     */
    },
    {
        /* introspect_cls */
        NULL, /* get_conn_cls */
        NULL, /* get_cap_flags */
        NULL, /* opt_query    */
    },
    {
        /* request_cls */
        fake_wait_request_wait, /* wait         */
        NULL,                   /* notify       */
        NULL,                   /* cancel       */
        NULL,                   /* specific     */
        NULL,                   /* optional     */
        fake_wait_request_free  /* free         */
    },
    {
        /* blob_cls */
        NULL, /* put          */
        NULL, /* get          */
        NULL, /* specific     */
        NULL  /* optional     */
    },
    {
        /* token_cls */
        NULL, /* cmp              */
        NULL, /* to_str           */
        NULL  /* from_str         */
    },
    NULL /* optional     */
};

herr_t
fake_wait_request_wait(void H5_ATTR_UNUSED *req, uint64_t H5_ATTR_UNUSED timeout,
                       H5VL_request_status_t *status)
{
    /* Set status if requested */
    if (status)
        *status = H5VL_REQUEST_STATUS_SUCCEED;

    return 0;
} /* end fake_wait_request_wait() */

herr_t
fake_wait_request_free(void H5_ATTR_UNUSED *req)
{
    return 0;
} /* end fake_wait_request_free() */

/*-------------------------------------------------------------------------
 * Function:    test_es_create
 *
 * Purpose:     Tests creating event sets.
 *
 * Return:      Success:    0
 *              Failure:    number of errors
 *
 *-------------------------------------------------------------------------
 */
static int
test_es_create(void)
{
    hid_t    es_id;        /* Event set ID */
    size_t   count;        /* # of events in set */
    size_t   num_errs;     /* # of failed events in set */
    uint64_t num_ops;      /* # of events inserted into set */
    bool     err_occurred; /* Whether an error has occurred */

    TESTING("event set creation");

    /* Create an event set */
    if ((es_id = H5EScreate()) < 0)
        TEST_ERROR;

    /* Query the # of events in empty event set */
    count = 0;
    if (H5ESget_count(es_id, &count) < 0)
        TEST_ERROR;
    if (count > 0)
        FAIL_PUTS_ERROR("should be empty event set");

    /* Check for errors */
    err_occurred = false;
    if (H5ESget_err_status(es_id, &err_occurred) < 0)
        TEST_ERROR;
    if (err_occurred)
        FAIL_PUTS_ERROR("should not be an error for the event set");

    /* Check errors count */
    num_errs = 0;
    if (H5ESget_err_count(es_id, &num_errs) < 0)
        TEST_ERROR;
    if (num_errs)
        FAIL_PUTS_ERROR("should not be any errors for the event set");

    /* Check errors count */
    num_ops = 0;
    if (H5ESget_op_counter(es_id, &num_ops) < 0)
        TEST_ERROR;
    if (num_ops)
        FAIL_PUTS_ERROR("should not be any operations for the event set yet");

    /* Close the event set */
    if (H5ESclose(es_id) < 0)
        TEST_ERROR;

    PASSED();
    return 0;

error:
    H5E_BEGIN_TRY
    {
        H5ESclose(es_id);
    }
    H5E_END_TRY
    return 1;
}

/*-------------------------------------------------------------------------
 * Function:    test_es_none
 *
 * Purpose:     Tests for passing H5ES_NONE to H5ES routines
 *
 * Return:      Success:    0
 *              Failure:    number of errors
 *
 *-------------------------------------------------------------------------
 */
static int
test_es_none(void)
{
    TESTING("event set H5ES_NONE");

    /* Wait */
    if (H5ESwait(H5ES_NONE, 0, NULL, NULL) < 0)
        TEST_ERROR;

    /* Cancel */
    if (H5EScancel(H5ES_NONE, NULL, NULL) < 0)
        TEST_ERROR;

    /* Get count */
    if (H5ESget_count(H5ES_NONE, NULL) < 0)
        TEST_ERROR;

    /* Get op counter */
    if (H5ESget_op_counter(H5ES_NONE, NULL) < 0)
        TEST_ERROR;

    /* Get error status */
    if (H5ESget_err_status(H5ES_NONE, NULL) < 0)
        TEST_ERROR;

    /* Get error count */
    if (H5ESget_err_count(H5ES_NONE, NULL) < 0)
        TEST_ERROR;

    /* Get error info */
    if (H5ESget_err_info(H5ES_NONE, 0, NULL, NULL) < 0)
        TEST_ERROR;

    /* Register insert function */
    if (H5ESregister_insert_func(H5ES_NONE, NULL, NULL) < 0)
        TEST_ERROR;

    /* Register complete function */
    if (H5ESregister_complete_func(H5ES_NONE, NULL, NULL) < 0)
        TEST_ERROR;

    /* Close */
    if (H5ESclose(H5ES_NONE) < 0)
        TEST_ERROR;

    PASSED();
    return 0;

error:
    return 1;
}

/*-------------------------------------------------------------------------
 * Function:    test_es_get_requests
 *
 * Purpose:     Tests getting requests from event set.
 *
 * Return:      Success:    0
 *              Failure:    number of errors
 *
 *-------------------------------------------------------------------------
 */
static int
test_es_get_requests(void)
{
    hid_t  es_id;            /* Event set ID */
    hid_t  connector_ids[2]; /* Connector IDs */
    void  *requests[2];      /* Requests */
    int    req_targets[2];   /* Dummy targets for void * requests */
    size_t count;            /* # of events in set */
    int    cmp_value;        /* Comparison value */
    bool   op_failed;        /* Whether an operation failed (unused) */

    TESTING("event set get requests");

    /* Create an event set */
    if ((es_id = H5EScreate()) < 0)
        TEST_ERROR;

    /* Get number of requests in event set */
    count = 3;
    if (H5ESget_requests(es_id, H5_ITER_NATIVE, NULL, NULL, 0, &count) < 0)
        TEST_ERROR;
    if (count != 0)
        TEST_ERROR;

    /* Get only connector IDs */
    count            = 3;
    connector_ids[0] = H5I_INVALID_HID;
    connector_ids[1] = H5I_INVALID_HID;
    if (H5ESget_requests(es_id, H5_ITER_NATIVE, connector_ids, NULL, 2, &count) < 0)
        TEST_ERROR;
    if (count != 0)
        TEST_ERROR;
    if (connector_ids[0] != H5I_INVALID_HID)
        TEST_ERROR;
    if (connector_ids[1] != H5I_INVALID_HID)
        TEST_ERROR;

    /* Get only requests */
    count       = 3;
    requests[0] = NULL;
    requests[1] = NULL;
    if (H5ESget_requests(es_id, H5_ITER_NATIVE, NULL, requests, 2, &count) < 0)
        TEST_ERROR;
    if (count != 0)
        TEST_ERROR;
    if (requests[0] != NULL)
        TEST_ERROR;
    if (requests[1] != NULL)
        TEST_ERROR;

    /* Get both */
    count            = 3;
    connector_ids[0] = H5I_INVALID_HID;
    connector_ids[1] = H5I_INVALID_HID;
    requests[0]      = NULL;
    requests[1]      = NULL;
    if (H5ESget_requests(es_id, H5_ITER_NATIVE, connector_ids, requests, 2, &count) < 0)
        TEST_ERROR;
    if (count != 0)
        TEST_ERROR;
    if (connector_ids[0] != H5I_INVALID_HID)
        TEST_ERROR;
    if (connector_ids[1] != H5I_INVALID_HID)
        TEST_ERROR;
    if (requests[0] != NULL)
        TEST_ERROR;
    if (requests[1] != NULL)
        TEST_ERROR;

    /* Insert event into event set */
    if (H5ESinsert_request(es_id, connector_ids_g[0], &req_targets[0]) < 0)
        TEST_ERROR;

    /* Get number of requests in event set */
    count = 0;
    if (H5ESget_requests(es_id, H5_ITER_NATIVE, NULL, NULL, 0, &count) < 0)
        TEST_ERROR;
    if (count != 1)
        TEST_ERROR;

    /* Get only connector IDs */
    count            = 0;
    connector_ids[0] = H5I_INVALID_HID;
    connector_ids[1] = H5I_INVALID_HID;
    if (H5ESget_requests(es_id, H5_ITER_NATIVE, connector_ids, NULL, 2, &count) < 0)
        TEST_ERROR;
    if (count != 1)
        TEST_ERROR;
    cmp_value = 0;
    if (H5VLcmp_connector_cls(&cmp_value, connector_ids[0], connector_ids_g[0]) < 0)
        TEST_ERROR;
    if (cmp_value)
        TEST_ERROR;
    if (H5Idec_ref(connector_ids[0]) < 0)
        TEST_ERROR;
    if (connector_ids[1] != H5I_INVALID_HID)
        TEST_ERROR;

    /* Get only requests */
    count       = 0;
    requests[0] = NULL;
    requests[1] = NULL;
    if (H5ESget_requests(es_id, H5_ITER_NATIVE, NULL, requests, 2, &count) < 0)
        TEST_ERROR;
    if (count != 1)
        TEST_ERROR;
    if (requests[0] != &req_targets[0])
        TEST_ERROR;
    if (requests[1] != NULL)
        TEST_ERROR;

    /* Get both */
    count            = 0;
    connector_ids[0] = H5I_INVALID_HID;
    connector_ids[1] = H5I_INVALID_HID;
    requests[0]      = NULL;
    requests[1]      = NULL;
    if (H5ESget_requests(es_id, H5_ITER_NATIVE, connector_ids, requests, 2, &count) < 0)
        TEST_ERROR;
    if (count != 1)
        TEST_ERROR;
    cmp_value = 0;
    if (H5VLcmp_connector_cls(&cmp_value, connector_ids[0], connector_ids_g[0]) < 0)
        TEST_ERROR;
    if (cmp_value)
        TEST_ERROR;
    if (H5Idec_ref(connector_ids[0]) < 0)
        TEST_ERROR;
    if (connector_ids[1] != H5I_INVALID_HID)
        TEST_ERROR;
    if (requests[0] != &req_targets[0])
        TEST_ERROR;
    if (requests[1] != NULL)
        TEST_ERROR;

    /* Insert second event into event set */
    if (H5ESinsert_request(es_id, connector_ids_g[1], &req_targets[1]) < 0)
        TEST_ERROR;

    /* Get number of requests in event set */
    count = 0;
    if (H5ESget_requests(es_id, H5_ITER_NATIVE, NULL, NULL, 0, &count) < 0)
        TEST_ERROR;
    if (count != 2)
        TEST_ERROR;

    /* Get only connector IDs */
    count            = 0;
    connector_ids[0] = H5I_INVALID_HID;
    connector_ids[1] = H5I_INVALID_HID;
    if (H5ESget_requests(es_id, H5_ITER_INC, connector_ids, NULL, 2, &count) < 0)
        TEST_ERROR;
    if (count != 2)
        TEST_ERROR;
    cmp_value = 0;
    if (H5VLcmp_connector_cls(&cmp_value, connector_ids[0], connector_ids_g[0]) < 0)
        TEST_ERROR;
    if (cmp_value)
        TEST_ERROR;
    if (H5Idec_ref(connector_ids[0]) < 0)
        TEST_ERROR;
    cmp_value = 0;
    if (H5VLcmp_connector_cls(&cmp_value, connector_ids[1], connector_ids_g[1]) < 0)
        TEST_ERROR;
    if (cmp_value)
        TEST_ERROR;
    if (H5Idec_ref(connector_ids[1]) < 0)
        TEST_ERROR;

    /* Try with H5_ITER_DEC */
    count            = 0;
    connector_ids[0] = H5I_INVALID_HID;
    connector_ids[1] = H5I_INVALID_HID;
    if (H5ESget_requests(es_id, H5_ITER_DEC, connector_ids, NULL, 2, &count) < 0)
        TEST_ERROR;
    if (count != 2)
        TEST_ERROR;
    cmp_value = 0;
    if (H5VLcmp_connector_cls(&cmp_value, connector_ids[0], connector_ids_g[1]) < 0)
        TEST_ERROR;
    if (cmp_value)
        TEST_ERROR;
    if (H5Idec_ref(connector_ids[0]) < 0)
        TEST_ERROR;
    cmp_value = 0;
    if (H5VLcmp_connector_cls(&cmp_value, connector_ids[1], connector_ids_g[0]) < 0)
        TEST_ERROR;
    if (cmp_value)
        TEST_ERROR;
    if (H5Idec_ref(connector_ids[1]) < 0)
        TEST_ERROR;

    /* Get only requests */
    count       = 0;
    requests[0] = NULL;
    requests[1] = NULL;
    if (H5ESget_requests(es_id, H5_ITER_INC, NULL, requests, 2, &count) < 0)
        TEST_ERROR;
    if (count != 2)
        TEST_ERROR;
    if (requests[0] != &req_targets[0])
        TEST_ERROR;
    if (requests[1] != &req_targets[1])
        TEST_ERROR;

    /* Try with H5_ITER_DEC */
    count       = 0;
    requests[0] = NULL;
    requests[1] = NULL;
    if (H5ESget_requests(es_id, H5_ITER_DEC, NULL, requests, 2, &count) < 0)
        TEST_ERROR;
    if (count != 2)
        TEST_ERROR;
    if (requests[0] != &req_targets[1])
        TEST_ERROR;
    if (requests[1] != &req_targets[0])
        TEST_ERROR;

    /* Get both */
    count            = 0;
    connector_ids[0] = H5I_INVALID_HID;
    connector_ids[1] = H5I_INVALID_HID;
    requests[0]      = NULL;
    requests[1]      = NULL;
    if (H5ESget_requests(es_id, H5_ITER_INC, connector_ids, requests, 2, &count) < 0)
        TEST_ERROR;
    if (count != 2)
        TEST_ERROR;
    cmp_value = 0;
    if (H5VLcmp_connector_cls(&cmp_value, connector_ids[0], connector_ids_g[0]) < 0)
        TEST_ERROR;
    if (cmp_value)
        TEST_ERROR;
    if (H5Idec_ref(connector_ids[0]) < 0)
        TEST_ERROR;
    cmp_value = 0;
    if (H5VLcmp_connector_cls(&cmp_value, connector_ids[1], connector_ids_g[1]) < 0)
        TEST_ERROR;
    if (cmp_value)
        TEST_ERROR;
    if (H5Idec_ref(connector_ids[1]) < 0)
        TEST_ERROR;
    if (requests[0] != &req_targets[0])
        TEST_ERROR;
    if (requests[1] != &req_targets[1])
        TEST_ERROR;

    /* Try with H5_ITER_DEC */
    count            = 0;
    connector_ids[0] = H5I_INVALID_HID;
    connector_ids[1] = H5I_INVALID_HID;
    requests[0]      = NULL;
    requests[1]      = NULL;
    if (H5ESget_requests(es_id, H5_ITER_DEC, connector_ids, requests, 2, &count) < 0)
        TEST_ERROR;
    if (count != 2)
        TEST_ERROR;
    cmp_value = 0;
    if (H5VLcmp_connector_cls(&cmp_value, connector_ids[0], connector_ids_g[1]) < 0)
        TEST_ERROR;
    if (cmp_value)
        TEST_ERROR;
    if (H5Idec_ref(connector_ids[0]) < 0)
        TEST_ERROR;
    cmp_value = 0;
    if (H5VLcmp_connector_cls(&cmp_value, connector_ids[1], connector_ids_g[0]) < 0)
        TEST_ERROR;
    if (cmp_value)
        TEST_ERROR;
    if (H5Idec_ref(connector_ids[1]) < 0)
        TEST_ERROR;
    if (requests[0] != &req_targets[1])
        TEST_ERROR;
    if (requests[1] != &req_targets[0])
        TEST_ERROR;

    /* Get only first connector ID */
    count            = 0;
    connector_ids[0] = H5I_INVALID_HID;
    connector_ids[1] = H5I_INVALID_HID;
    if (H5ESget_requests(es_id, H5_ITER_INC, connector_ids, NULL, 1, &count) < 0)
        TEST_ERROR;
    if (count != 2)
        TEST_ERROR;
    cmp_value = 0;
    if (H5VLcmp_connector_cls(&cmp_value, connector_ids[0], connector_ids_g[0]) < 0)
        TEST_ERROR;
    if (cmp_value)
        TEST_ERROR;
    if (H5Idec_ref(connector_ids[0]) < 0)
        TEST_ERROR;
    if (connector_ids[1] != H5I_INVALID_HID)
        TEST_ERROR;

    /* Try with H5_ITER_DEC */
    count            = 0;
    connector_ids[0] = H5I_INVALID_HID;
    connector_ids[1] = H5I_INVALID_HID;
    if (H5ESget_requests(es_id, H5_ITER_DEC, connector_ids, NULL, 1, &count) < 0)
        TEST_ERROR;
    if (count != 2)
        TEST_ERROR;
    cmp_value = 0;
    if (H5VLcmp_connector_cls(&cmp_value, connector_ids[0], connector_ids_g[1]) < 0)
        TEST_ERROR;
    if (cmp_value)
        TEST_ERROR;
    if (H5Idec_ref(connector_ids[0]) < 0)
        TEST_ERROR;
    if (connector_ids[1] != H5I_INVALID_HID)
        TEST_ERROR;

    /* Get only first request */
    count       = 0;
    requests[0] = NULL;
    requests[1] = NULL;
    if (H5ESget_requests(es_id, H5_ITER_INC, NULL, requests, 1, &count) < 0)
        TEST_ERROR;
    if (count != 2)
        TEST_ERROR;
    if (requests[0] != &req_targets[0])
        TEST_ERROR;
    if (requests[1] != NULL)
        TEST_ERROR;

    /* Try with H5_ITER_DEC */
    count       = 0;
    requests[0] = NULL;
    requests[1] = NULL;
    if (H5ESget_requests(es_id, H5_ITER_DEC, NULL, requests, 1, &count) < 0)
        TEST_ERROR;
    if (count != 2)
        TEST_ERROR;
    if (requests[0] != &req_targets[1])
        TEST_ERROR;
    if (requests[1] != NULL)
        TEST_ERROR;

    /* Get only first of both */
    count            = 0;
    connector_ids[0] = H5I_INVALID_HID;
    connector_ids[1] = H5I_INVALID_HID;
    requests[0]      = NULL;
    requests[1]      = NULL;
    if (H5ESget_requests(es_id, H5_ITER_INC, connector_ids, requests, 1, &count) < 0)
        TEST_ERROR;
    cmp_value = 0;
    if (H5VLcmp_connector_cls(&cmp_value, connector_ids[0], connector_ids_g[0]) < 0)
        TEST_ERROR;
    if (cmp_value)
        TEST_ERROR;
    if (H5Idec_ref(connector_ids[0]) < 0)
        TEST_ERROR;
    if (connector_ids[1] != H5I_INVALID_HID)
        TEST_ERROR;
    if (requests[0] != &req_targets[0])
        TEST_ERROR;
    if (requests[1] != NULL)
        TEST_ERROR;

    /* Try with H5_ITER_DEC */
    count            = 0;
    connector_ids[0] = H5I_INVALID_HID;
    connector_ids[1] = H5I_INVALID_HID;
    requests[0]      = NULL;
    requests[1]      = NULL;
    if (H5ESget_requests(es_id, H5_ITER_DEC, connector_ids, requests, 1, &count) < 0)
        TEST_ERROR;
    cmp_value = 0;
    if (H5VLcmp_connector_cls(&cmp_value, connector_ids[0], connector_ids_g[1]) < 0)
        TEST_ERROR;
    if (cmp_value)
        TEST_ERROR;
    if (H5Idec_ref(connector_ids[0]) < 0)
        TEST_ERROR;
    if (connector_ids[1] != H5I_INVALID_HID)
        TEST_ERROR;
    if (requests[0] != &req_targets[1])
        TEST_ERROR;
    if (requests[1] != NULL)
        TEST_ERROR;

    /* Close the event set */
    if (H5ESwait(es_id, 10000000, &count, &op_failed) < 0)
        TEST_ERROR;
    if (H5ESclose(es_id) < 0)
        TEST_ERROR;

    PASSED();
    return 0;

error:
    H5E_BEGIN_TRY
    {
        H5ESclose(es_id);
    }
    H5E_END_TRY
    return 1;
}

typedef struct {
    H5VL_request_status_t status;
} reg_mock_req_t;

static herr_t
reg_mock_req_wait(void *req, uint64_t H5_ATTR_UNUSED timeout, H5VL_request_status_t *status)
{
    reg_mock_req_t *r = (reg_mock_req_t *)req;
    *status           = r->status;
    return 0;
}

static herr_t
reg_mock_req_cancel(void *req, H5VL_request_status_t *status)
{
    reg_mock_req_t *r = (reg_mock_req_t *)req;
    r->status         = H5VL_REQUEST_STATUS_CANCELED;
    *status           = H5VL_REQUEST_STATUS_CANCELED;
    return 0;
}

static herr_t
reg_mock_req_specific(void H5_ATTR_UNUSED *req, H5VL_request_specific_args_t *args)
{
    if (args->op_type == H5VL_REQUEST_GET_ERR_STACK) {
        hid_t estk = H5Ecreate_stack();
        if (estk < 0)
            return FAIL;
        H5Epush2(estk, __FILE__, __func__, __LINE__, H5E_ERR_CLS_g, H5E_DATASET, H5E_READERROR, "mock fail");
        args->args.get_err_stack.err_stack_id = estk;
    }
    else if (args->op_type == H5VL_REQUEST_GET_EXEC_TIME) {
        if (args->args.get_exec_time.exec_ts)
            *args->args.get_exec_time.exec_ts = 1;
        if (args->args.get_exec_time.exec_time)
            *args->args.get_exec_time.exec_time = 2;
    }
    return 0;
}

static herr_t
reg_mock_req_free(void *req)
{
    free(req);
    return 0;
}

static void *
reg_mock_file_create(const char H5_ATTR_UNUSED *name, unsigned H5_ATTR_UNUSED flags,
                     hid_t H5_ATTR_UNUSED fcpl, hid_t H5_ATTR_UNUSED fapl, hid_t H5_ATTR_UNUSED dxpl,
                     void **req)
{
    if (req) {
        reg_mock_req_t *r = (reg_mock_req_t *)calloc(1, sizeof(reg_mock_req_t));
        if (!r)
            return NULL;
        r->status = H5VL_REQUEST_STATUS_SUCCEED;
        *req      = r;
    }
    return calloc(1, sizeof(int));
}

static herr_t
reg_mock_opt_query(void H5_ATTR_UNUSED *obj, H5VL_subclass_t H5_ATTR_UNUSED cls, int H5_ATTR_UNUSED opt_type,
                   uint64_t *flags)
{
    if (flags)
        *flags = 0;
    return 0;
}

static herr_t
reg_mock_file_close(void *file, hid_t H5_ATTR_UNUSED dxpl, void H5_ATTR_UNUSED **req)
{
    free(file);
    return 0;
}

/*-------------------------------------------------------------------------
 * Function:    test_es_list_errinfo_and_passthru
 *
 * Purpose:     Regression tests for:
 *              - VL-8: H5ESget_err_info on H5ESinsert_request (NULL op_info)
 *              - VL-2: H5ES__list_remove updating el->tail & list_append prev
 *              - VL-3: pass_through VOL not prematurely freeing wrapper in
 *                      request_wait / request_cancel
 *-------------------------------------------------------------------------
 */
static int
test_es_list_errinfo_and_passthru(void)
{
    H5VL_class_t             cls;
    hid_t                    conn_id = H5I_INVALID_HID, pt_id = H5I_INVALID_HID;
    hid_t                    es = H5I_INVALID_HID, fapl = H5I_INVALID_HID, fid = H5I_INVALID_HID;
    size_t                   num_in_prog = 0, num_cleared = 0;
    bool                     op_failed = false;
    int                      nfail     = 0;
    H5VL_pass_through_info_t pt_info;

    TESTING("event set err_info on inserted requests, tail removal, and pass_through async lifetime");

    memset(&cls, 0, sizeof(cls));
    cls.version                  = H5VL_VERSION;
    cls.value                    = (H5VL_class_value_t)505;
    cls.name                     = "reg_mock_async_vol";
    cls.conn_version             = 1;
    cls.cap_flags                = H5VL_CAP_FLAG_ASYNC;
    cls.file_cls.create          = reg_mock_file_create;
    cls.file_cls.close           = reg_mock_file_close;
    cls.introspect_cls.opt_query = reg_mock_opt_query;
    cls.request_cls.wait         = reg_mock_req_wait;
    cls.request_cls.cancel       = reg_mock_req_cancel;
    cls.request_cls.specific     = reg_mock_req_specific;
    cls.request_cls.free         = reg_mock_req_free;

    if ((conn_id = H5VLregister_connector(&cls, H5P_DEFAULT)) < 0)
        TEST_ERROR;

    /* 1. VL-8: H5ESget_err_info on failed H5ESinsert_request with NULL op_info strings */
    {
        reg_mock_req_t *rfail = (reg_mock_req_t *)calloc(1, sizeof(reg_mock_req_t));
        H5ES_err_info_t err_info;
        herr_t          st;

        if (!rfail || (es = H5EScreate()) < 0)
            TEST_ERROR;
        rfail->status = H5VL_REQUEST_STATUS_FAIL;
        if (H5ESinsert_request(es, conn_id, rfail) < 0)
            TEST_ERROR;
        if (H5ESwait(es, H5ES_WAIT_FOREVER, &num_in_prog, &op_failed) < 0 || !op_failed)
            TEST_ERROR;
        memset(&err_info, 0, sizeof(err_info));
        H5E_BEGIN_TRY
        {
            st = H5ESget_err_info(es, 1, &err_info, &num_cleared);
        }
        H5E_END_TRY
        if (st < 0 || num_cleared != 1) {
            H5_FAILED();
            puts("    H5ESget_err_info failed on event inserted via H5ESinsert_request");
            nfail++;
        }
        else if (H5ESfree_err_info(1, &err_info) < 0)
            TEST_ERROR;
        if (H5ESclose(es) < 0)
            TEST_ERROR;
        es = H5I_INVALID_HID;
    }

    /* 2. VL-2: Removing tail of >=2-element active list must update el->tail */
    {
        reg_mock_req_t *r1 = (reg_mock_req_t *)calloc(1, sizeof(reg_mock_req_t));
        reg_mock_req_t *r2 = (reg_mock_req_t *)calloc(1, sizeof(reg_mock_req_t));
        reg_mock_req_t *r3 = (reg_mock_req_t *)calloc(1, sizeof(reg_mock_req_t));

        if (!r1 || !r2 || !r3 || (es = H5EScreate()) < 0)
            TEST_ERROR;
        r1->status = H5VL_REQUEST_STATUS_IN_PROGRESS;
        r2->status = H5VL_REQUEST_STATUS_SUCCEED;
        r3->status = H5VL_REQUEST_STATUS_SUCCEED;

        if (H5ESinsert_request(es, conn_id, r1) < 0 || H5ESinsert_request(es, conn_id, r2) < 0)
            TEST_ERROR;
        if (H5ESwait(es, 0, &num_in_prog, &op_failed) < 0 || num_in_prog != 1)
            TEST_ERROR;
        /* Appending r3 touches active.tail; previously UAF into freed ev2 */
        if (H5ESinsert_request(es, conn_id, r3) < 0)
            TEST_ERROR;
        r1->status = H5VL_REQUEST_STATUS_SUCCEED;
        if (H5ESwait(es, H5ES_WAIT_FOREVER, &num_in_prog, &op_failed) < 0 || num_in_prog != 0)
            TEST_ERROR;
        if (H5ESclose(es) < 0)
            TEST_ERROR;
        es = H5I_INVALID_HID;
    }

    /* 3. VL-3: Async op through pass_through VOL must not UAF/double-free on wait */
    if ((pt_id = H5VLregister_connector_by_name(H5VL_PASSTHRU_NAME, H5P_DEFAULT)) < 0)
        TEST_ERROR;
    pt_info.under_vol_id   = conn_id;
    pt_info.under_vol_info = NULL;
    if ((fapl = H5Pcreate(H5P_FILE_ACCESS)) < 0 || H5Pset_vol(fapl, pt_id, &pt_info) < 0)
        TEST_ERROR;
    if ((es = H5EScreate()) < 0)
        TEST_ERROR;
    if ((fid = H5Fcreate_async("dummy_pt_async_reg.h5", H5F_ACC_TRUNC, H5P_DEFAULT, fapl, es)) < 0)
        TEST_ERROR;
    if (H5ESwait(es, H5ES_WAIT_FOREVER, &num_in_prog, &op_failed) < 0 || num_in_prog != 0 || op_failed)
        TEST_ERROR;

    if (H5Fclose(fid) < 0 || H5ESclose(es) < 0 || H5Pclose(fapl) < 0)
        TEST_ERROR;
    if (H5VLunregister_connector(pt_id) < 0 || H5VLunregister_connector(conn_id) < 0)
        TEST_ERROR;

    if (nfail > 0)
        return 1;

    PASSED();
    return 0;

error:
    H5E_BEGIN_TRY
    {
        H5Fclose(fid);
        H5ESclose(es);
        H5Pclose(fapl);
        if (pt_id >= 0)
            H5VLunregister_connector(pt_id);
        if (conn_id >= 0)
            H5VLunregister_connector(conn_id);
    }
    H5E_END_TRY
    return 1;
}

/*-------------------------------------------------------------------------
 * Function:    main
 *
 * Purpose:     Tests event sets
 *
 * Return:      Success: EXIT_SUCCESS
 *              Failure: EXIT_FAILURE
 *
 *-------------------------------------------------------------------------
 */
int
main(void)
{
    hid_t fapl_id = H5I_INVALID_HID; /* File access property list */
    int   i;                         /* Local index variable */
    int   nerrors = 0;               /* Error count */

    /* Setup */
    h5_test_init();
    fapl_id = h5_fileaccess();

    /* Register dummy connector IDs */
    for (i = 0; i < EVENT_SET_NUM_CONNECTOR_IDS; i++)
        if ((connector_ids_g[i] = H5VLregister_connector(&fake_wait_vol_g, H5P_DEFAULT)) < 0)
            TEST_ERROR;

    /* Tests */
    nerrors += test_es_list_errinfo_and_passthru();
    nerrors += test_es_create();
    nerrors += test_es_none();
    nerrors += test_es_get_requests();

    /* Unregister dummy connectors */
    for (i = 0; i < EVENT_SET_NUM_CONNECTOR_IDS; i++)
        if (H5VLunregister_connector(connector_ids_g[i]) < 0)
            TEST_ERROR;

    /* Cleanup */
    h5_cleanup(FILENAME, fapl_id);

    /* Check for any errors */
    if (nerrors)
        goto error;

    /* Report status */
    puts("All event set tests passed.");

    exit(EXIT_SUCCESS);

error:
    puts("***** EVENT SET TESTS FAILED *****");
    exit(EXIT_FAILURE);
} /* end main() */
