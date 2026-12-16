(() => {
    const key = "omnomnomics-explorer-session";
    const incoming = new URLSearchParams(location.hash.slice(1)).get("session");
    let token = /^[a-f0-9]{64}$/.test(incoming || "") ? incoming : "";
    try {
        if (token) sessionStorage.setItem(key, token);
        else token = sessionStorage.getItem(key) || "";
    } catch (error) {
        // The current tab can still authenticate without browser storage.
    }
    if (incoming) history.replaceState(null, "", location.pathname + location.search);

    const status = () => document.getElementById("portable-status");
    $(document).on("shiny:sessioninitialized", () => {
        if (token) Shiny.setInputValue("portable_token", token, {priority: "event"});
        else status().textContent = "Open Explorer from its launcher.";
    });
    $(document).on("shiny:disconnected", () => {
        document.getElementById("portable-content").hidden = true;
        status().hidden = false;
        status().textContent = "The local Explorer has stopped. Reopen it from its launcher.";
    });
    Shiny.addCustomMessageHandler("portable-ready", (ready) => {
        if (!ready) return;
        $("#portable-content").prop("hidden", false).trigger("shown");
        status().hidden = true;
    });
})();
