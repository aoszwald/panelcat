# Use Shiny's existing Bootstrap assets for the startup agreement. The text
# scrolls independently; acknowledgment remains visible and dismisses locally.
panelcat_disclaimer_paragraphs <- function() {
  c(
    "PanelCAT uses specifications of NGS panels (target region files) and public scientific databases (RefSeq, ClinVar, COSMIC) to visualise and compare target regions of NGS Panels. PanelCAT is intended to inform researchers on panel target regions by providing a visualisation of existing data, and to assist in researchers' choice of NGS panels for experimental purposes. The results of PanelCAT are not suggestions for any specific product or manufacturer. The results of this software are for informational use only, research use only, and come with absolutely no guarantee of any form. The results provided by PanelCAT are highly dependent on the input, and on external databases, which are not controlled by PanelCAT.",
    "The results of this software are NOT intended for medical purposes, e.g., medical advice, diagnosis, prevention, or treatment decisions. As such, this software is NOT intended to assist in a medical setting in determining, e.g., physiological and pathological states, congenital conditions or predisposition, recipient safety or compatibility, treatment response or interactions, or in monitoring therapeutic measures.",
    "Medical tests may only performed by certified and authorised professionals, using devices in accordance with EU 745/2017 (MDR) or EU 746/2017 (IVDR). This software is intended for research-use only and does NOT constitute a medical device according to EU 745/2017 (MDR), and does NOT constitute an in-vitro diagnostic medial device, or an accessory for an in vitro diagnostic medical device, according to EU 746/2017 (IVDR)"
  )
}

panelcat_disclaimer <- function() {
  dialog <- shiny::modalDialog(
    lapply(panelcat_disclaimer_paragraphs(), shiny::tags$p),
    title = shiny::tags$span(id = "panelcat-disclaimer-title", "DISCLAIMER and user agreement:"),
    footer = shiny::actionButton(
      "panelcat_disclaimer_accept", "I understand and agree.", class = "btn-primary",
      `data-dismiss` = "modal", `data-bs-dismiss` = "modal"
    ),
    size = "l", easyClose = FALSE, fade = FALSE
  )
  htmltools::tagQuery(dialog)$
    addClass("panelcat-disclaimer")$
    addAttrs(role = "dialog", `aria-modal` = "true", `aria-labelledby` = "panelcat-disclaimer-title")$
    find(".modal-body")$
    addAttrs(tabindex = "0", role = "region", `aria-label` = "Disclaimer text")$
    allTags()
}

panelcat_disclaimer_css <- function() {
  "
  #shiny-modal.panelcat-disclaimer { font-size: 16px; }
  #shiny-modal.panelcat-disclaimer .modal-dialog {
    width: calc(100% - 24px);
    max-width: 900px;
    margin: 12px auto;
    margin-top: calc(12px + env(safe-area-inset-top, 0px));
    margin-bottom: calc(12px + env(safe-area-inset-bottom, 0px));
  }
  #shiny-modal.panelcat-disclaimer .modal-content {
    display: flex;
    flex-direction: column;
    max-height: calc(80vh - 24px);
    max-height: calc(100dvh - 24px - env(safe-area-inset-top, 0px) - env(safe-area-inset-bottom, 0px));
    overflow: hidden;
  }
  #shiny-modal.panelcat-disclaimer .modal-header,
  #shiny-modal.panelcat-disclaimer .modal-footer { flex: 0 0 auto; }
  #shiny-modal.panelcat-disclaimer .modal-title { font-size: 1.125em; }
  #shiny-modal.panelcat-disclaimer .modal-body {
    flex: 0 1 auto;
    min-height: 0;
    overflow-y: auto;
    overflow-wrap: break-word;
    overscroll-behavior: contain;
    -webkit-overflow-scrolling: touch;
    line-height: 1.5;
  }
  #shiny-modal.panelcat-disclaimer .modal-footer .btn {
    min-height: 44px;
    max-width: 100%;
    white-space: normal;
    font-size: inherit;
    background-color: #00008b;
    border-color: #00008b;
    color: #fff;
  }
  #shiny-modal.panelcat-disclaimer .modal-body:focus,
  #shiny-modal.panelcat-disclaimer .modal-footer .btn:focus {
    outline: 2px solid #337ab7;
    outline-offset: -3px;
  }
  "
}
