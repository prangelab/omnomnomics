import AppKit
import WebKit

final class Explorer: NSObject, NSApplicationDelegate, WKNavigationDelegate, WKDownloadDelegate {
    let window = NSWindow(contentRect: NSRect(x: 0, y: 0, width: 1180, height: 800),
                          styleMask: [.titled, .closable, .miniaturizable, .resizable],
                          backing: .buffered, defer: false)
    let status = NSTextField(labelWithString: "Open or drop a project or its DE_calling folder.")
    private let recent = NSMenu(title: "Open Recent")
    private let container = NSView()
    private var backend: Backend?
    private var web: WKWebView?
    private var origin: URL?
    private var transfers: [ObjectIdentifier: (temporary: URL, destination: URL)] = [:]
    #if EXPLORER_SMOKE
    let smoke = Smoke()
    var testWebView: WKWebView? { web }
    #endif

    func applicationDidFinishLaunching(_ notification: Notification) {
        let bar = NSMenu()
        NSApp.mainMenu = bar
        let appMenu = NSMenu()
        bar.addItem(withTitle: "", action: nil, keyEquivalent: "").submenu = appMenu
        appMenu.addItem(withTitle: "Quit Omnomnomics DE Explorer", action: #selector(NSApp.terminate(_:)), keyEquivalent: "q")
        let file = NSMenu(title: "File")
        bar.addItem(withTitle: "", action: nil, keyEquivalent: "").submenu = file
        file.addItem(withTitle: "Open Project…", action: #selector(choose), keyEquivalent: "o").target = self
        file.addItem(withTitle: "Open Recent", action: nil, keyEquivalent: "").submenu = recent
        let edit = NSMenu(title: "Edit")
        bar.addItem(withTitle: "", action: nil, keyEquivalent: "").submenu = edit
        for (name, action, key) in [("Cut", "cut:", "x"), ("Copy", "copy:", "c"), ("Paste", "paste:", "v"), ("Select All", "selectAll:", "a")] {
            edit.addItem(withTitle: name, action: NSSelectorFromString(action), keyEquivalent: key)
        }
        refreshRecent()
        let open = NSButton(title: "Open Project…", target: self, action: #selector(choose))
        let header = NSStackView(views: [open, status])
        header.spacing = 12
        status.lineBreakMode = .byTruncatingMiddle
        status.setContentCompressionResistancePriority(.defaultLow, for: .horizontal)
        let content = ProjectDropView()
        content.registerForDraggedTypes([.fileURL])
        content.openFolder = { [weak self] url in self?.openProject(url) }
        for v in [header, container] { v.translatesAutoresizingMaskIntoConstraints = false; content.addSubview(v) }
        NSLayoutConstraint.activate([
            header.leadingAnchor.constraint(equalTo: content.leadingAnchor, constant: 12),
            header.trailingAnchor.constraint(lessThanOrEqualTo: content.trailingAnchor, constant: -12),
            header.topAnchor.constraint(equalTo: content.topAnchor, constant: 8),
            container.topAnchor.constraint(equalTo: header.bottomAnchor, constant: 8),
            container.leadingAnchor.constraint(equalTo: content.leadingAnchor), container.trailingAnchor.constraint(equalTo: content.trailingAnchor),
            container.bottomAnchor.constraint(equalTo: content.bottomAnchor)
        ])
        window.title = "Omnomnomics DE Explorer"
        window.contentView = content
        window.minSize = NSSize(width: 720, height: 480)
        window.center()
        window.makeKeyAndOrderFront(nil)
        NSApp.activate(ignoringOtherApps: true)
        #if EXPLORER_SMOKE
        smoke.start(self)
        #endif
    }

    @objc func choose() {
        let panel = NSOpenPanel()
        panel.canChooseDirectories = true
        panel.canChooseFiles = false
        panel.prompt = "Open Project"
        panel.beginSheetModal(for: window) { response in
            if response == .OK, let url = panel.url { self.openProject(url) }
        }
    }
    @objc private func openRecent(_ item: NSMenuItem) {
        if let url = item.representedObject as? URL { openProject(url) }
    }
    private func refreshRecent() {
        recent.removeAllItems()
        for url in NSDocumentController.shared.recentDocumentURLs {
            let item = recent.addItem(withTitle: url.path, action: #selector(openRecent(_:)), keyEquivalent: "")
            item.representedObject = url
            item.target = self
        }
    }

    func openProject(_ url: URL) {
        closeProject()
        status.stringValue = "Opening \(url.lastPathComponent)…"
        do {
            let session = try Backend(project: url)
            backend = session
            try session.launch(ready: { [weak self, weak session] endpoint in
                guard let self, let session, self.backend === session else { return }
                self.display(endpoint, session)
            }, failed: { [weak self, weak session] message in
                guard let self, self.backend === session else { return }
                self.fail(message)
            })
        } catch { fail(error.localizedDescription) }
    }

    private func display(_ endpoint: URL, _ session: Backend) {
        let configuration = WKWebViewConfiguration()
        configuration.websiteDataStore = .nonPersistent()
        let view = ProjectWebView(frame: container.bounds, configuration: configuration)
        view.registerForDraggedTypes(Array(Set(view.registeredDraggedTypes + [.fileURL])))
        view.openFolder = { [weak self] url in self?.openProject(url) }
        view.autoresizingMask = [.width, .height]
        view.navigationDelegate = self
        web = view
        origin = endpoint
        container.addSubview(view)
        guard let cookie = HTTPCookie(properties: [.name: "omnom_session", .value: session.token,
            .domain: "127.0.0.1", .path: "/", HTTPCookiePropertyKey("HttpOnly"): "TRUE",
            HTTPCookiePropertyKey("SameSite"): "Strict"]) else { fail("Could not initialize the local session."); return }
        configuration.websiteDataStore.httpCookieStore.setCookie(cookie) { [weak self, weak view] in
            guard let self, let view, self.web === view else { return }
            view.load(URLRequest(url: endpoint))
        }
    }

    private func isLocal(_ url: URL?) -> Bool {
        guard let url, let origin else { return false }
        return url.scheme == origin.scheme && url.host == origin.host && url.port == origin.port && url.user == nil
    }
    func webView(_ view: WKWebView, decidePolicyFor action: WKNavigationAction,
                 decisionHandler: @escaping (WKNavigationActionPolicy) -> Void) {
        guard view === web, isLocal(action.request.url) else { decisionHandler(.cancel); return }
        let path = action.request.url?.path ?? ""
        if path.hasPrefix("/session/") && path.contains("/download/") { decisionHandler(.download) }
        else { decisionHandler(action.targetFrame?.isMainFrame == true ? .allow : .cancel) }
    }
    func webView(_ view: WKWebView, didFinish navigation: WKNavigation!) {
        guard view === web, let session = backend else { return }
        NSDocumentController.shared.noteNewRecentDocumentURL(session.project)
        refreshRecent()
        status.stringValue = session.project.path
        #if EXPLORER_SMOKE
        smoke.loaded(view, self)
        #endif
    }
    func webView(_ view: WKWebView, didFailProvisionalNavigation navigation: WKNavigation!, withError error: Error) {
        guard view === web, (error as NSError).code != NSURLErrorCancelled else { return }
        fail(error.localizedDescription)
    }
    func webView(_ view: WKWebView, didFail navigation: WKNavigation!, withError error: Error) {
        guard view === web, (error as NSError).code != NSURLErrorCancelled else { return }
        fail(error.localizedDescription)
    }
    func webViewWebContentProcessDidTerminate(_ view: WKWebView) {
        if view === web { fail("The Explorer window stopped responding. Open the project again.") }
    }
    func webView(_ view: WKWebView, navigationAction: WKNavigationAction, didBecome download: WKDownload) {
        download.delegate = self
    }
    func download(_ download: WKDownload, willPerformHTTPRedirection response: HTTPURLResponse,
                  newRequest request: URLRequest, decisionHandler: @escaping (WKDownload.RedirectPolicy) -> Void) {
        decisionHandler(.cancel)
    }
    func download(_ download: WKDownload, decideDestinationUsing response: URLResponse, suggestedFilename: String,
                  completionHandler: @escaping (URL?) -> Void) {
        guard isLocal(response.url), (response as? HTTPURLResponse)?.statusCode == 200,
              let session = backend else {
            completionHandler(nil)
            status.stringValue = "The export could not be retrieved."
            return
        }
        let transferID = ObjectIdentifier(download)
        let accept: (URL?) -> Void = { destination in
            guard let destination, self.backend === session else { completionHandler(nil); return }
            let target = destination.deletingLastPathComponent().resolvingSymlinksInPath()
                .appendingPathComponent(destination.lastPathComponent)
            let root = session.project.lastPathComponent == "DE_calling" ? session.project : session.project.appendingPathComponent("DE_calling")
            let parent = target.deletingLastPathComponent()
            let manager = FileManager.default
            let protected = [root, Bundle.main.bundleURL].map { $0.resolvingSymlinksInPath() }
            guard !protected.contains(where: {
                var relationship = FileManager.URLRelationship.other
                try? manager.getRelationship(&relationship, ofDirectoryAt: $0, toItemAt: parent)
                return relationship == .same || relationship == .contains
            }) else {
                self.status.stringValue = "Choose a destination outside the result tree and the app."
                completionHandler(nil)
                return
            }
            let temp = session.directory.appendingPathComponent(UUID().uuidString)
            self.transfers[transferID] = (temp, target)
            completionHandler(temp)
        }

        let name = URL(fileURLWithPath: suggestedFilename).lastPathComponent
        #if EXPLORER_SMOKE
        if let destination = smoke.automatedDestination(name) {
            accept(destination)
            return
        }
        #endif
        let panel = NSSavePanel()
        panel.nameFieldStringValue = name
        panel.canCreateDirectories = true
        #if EXPLORER_SMOKE
        smoke.prepare(panel)
        #endif
        panel.beginSheetModal(for: window) { response in
            accept(response == .OK ? panel.url : nil)
        }
    }

    func downloadDidFinish(_ download: WKDownload) {
        guard let item = transfers.removeValue(forKey: ObjectIdentifier(download)) else { return }
        do {
            let data = try Data(contentsOf: item.temporary, options: .mappedIfSafe)
            try data.write(to: item.destination, options: .atomic)
            try FileManager.default.removeItem(at: item.temporary)
            status.stringValue = "Saved \(item.destination.path)"
            #if EXPLORER_SMOKE
            smoke.saved(item.destination, self)
            #endif
        } catch { status.stringValue = "Export failed: \(error.localizedDescription)" }
    }
    func download(_ download: WKDownload, didFailWithError error: Error, resumeData: Data?) {
        guard transfers.removeValue(forKey: ObjectIdentifier(download)) != nil else { return }
        status.stringValue = "Export failed: \(error.localizedDescription)"
    }
    func fail(_ message: String) {
        closeProject()
        status.stringValue = "Could not open project"
        #if EXPLORER_SMOKE
        if smoke.handlesFailure(message, self) { return }
        #endif
        let alert = NSAlert()
        alert.messageText = status.stringValue
        alert.informativeText = message
        alert.beginSheetModal(for: window)
    }
    private func closeProject() {
        web?.navigationDelegate = nil
        web?.stopLoading()
        web?.removeFromSuperview()
        web = nil
        origin = nil
        backend?.stop()
        backend = nil
        transfers.removeAll()
    }
    func applicationShouldTerminateAfterLastWindowClosed(_ sender: NSApplication) -> Bool { true }
    func applicationWillTerminate(_ notification: Notification) { closeProject() }
}

let application = NSApplication.shared
let delegate = Explorer()
application.setActivationPolicy(.regular)
application.delegate = delegate
application.run()
