import React, { useState } from 'react'
import { Send, CheckCircle, AlertCircle } from 'lucide-react'
import { Button, buttonVariants } from '@/components/ui/button'
import { Input } from '@/components/ui/input'
import { Textarea } from '@/components/ui/textarea'
import { Label } from '@/components/ui/label'
import emailjs from '@emailjs/browser'

export function ContactDialog() {
  const [formData, setFormData] = useState({
    name: '',
    email: '',
    subject: '',
    message: ''
  })
  const [isSubmitting, setIsSubmitting] = useState(false)
  const [submitStatus, setSubmitStatus] = useState<'idle' | 'success' | 'error'>('idle')
  const [showEmailForm, setShowEmailForm] = useState(false)

  const handleInputChange = (e: React.ChangeEvent<HTMLInputElement | HTMLTextAreaElement>) => {
    const { name, value } = e.target
    setFormData(prev => ({ ...prev, [name]: value }))
  }

  const handleSubmit = async (e: React.FormEvent) => {
    e.preventDefault()
    setIsSubmitting(true)
    setSubmitStatus('idle')

    try {
      // Configure with your EmailJS credentials
      const result = await emailjs.send(
        'service_m58e32j',
        'template_po0safd',
        {
          name: formData.name,
          email: formData.email,
          title: formData.subject,
          message: formData.message
        },
        'qS1BL05ocjba4E3nE'
      )

      if (result.text === 'OK') {
        setSubmitStatus('success')
        setFormData({ name: '', email: '', subject: '', message: '' })
        setTimeout(() => setShowEmailForm(false), 2000)
      }
    } catch (error) {
      console.error('Email send error:', error)
      setSubmitStatus('error')
    } finally {
      setIsSubmitting(false)
    }
  }

  return (
    <div className="space-y-6">
      <section className="border-t border-line pt-4">
        <h3 className="text-xl font-medium">Documentation</h3>
        <p className="mt-1 text-dim">Setup, model choice and a guide to every agent.</p>
        <a className={buttonVariants({ variant: 'outline', size: 'sm', className: 'mt-3' })} href="https://docs.cassia.bio/en" target="_blank" rel="noopener noreferrer">Open the docs</a>
      </section>

      <section className="border-t border-line pt-4">
        <h3 className="text-xl font-medium">Report a problem</h3>
        <p className="mt-1 text-dim">Browse known issues, or open a new one with the error message and the steps that led to it.</p>
        <a className={buttonVariants({ variant: 'outline', size: 'sm', className: 'mt-3' })} href="https://github.com/ElliotXie/CASSIA/issues" target="_blank" rel="noopener noreferrer">Open GitHub issues</a>
      </section>

      <section className="border-t border-line pt-4">
        <h3 className="text-xl font-medium">Write to us</h3>
        <p className="mt-1 text-dim">For questions about your analysis: <a className="text-brand underline underline-offset-4" href="mailto:xie227@wisc.edu">xie227@wisc.edu</a></p>
        {!showEmailForm && <Button variant="outline" size="sm" className="mt-3" onClick={() => setShowEmailForm(true)}>Write a message</Button>}
        {showEmailForm && (
          <div className="mt-4">
            <form onSubmit={handleSubmit} className="space-y-4">
                  <div className="grid grid-cols-2 gap-4">
                    <div>
                      <Label htmlFor="name">Name</Label>
                      <Input
                        id="name"
                        name="name"
                        value={formData.name}
                        onChange={handleInputChange}
                        required
                        placeholder="Your name"
                      />
                    </div>
                    <div>
                      <Label htmlFor="email">Email</Label>
                      <Input
                        id="email"
                        name="email"
                        type="email"
                        value={formData.email}
                        onChange={handleInputChange}
                        required
                        placeholder="your.email@example.com"
                      />
                    </div>
                  </div>
                  <div>
                    <Label htmlFor="subject">Subject</Label>
                    <Input
                      id="subject"
                      name="subject"
                      value={formData.subject}
                      onChange={handleInputChange}
                      required
                      placeholder="Brief description of your issue"
                    />
                  </div>
                  <div>
                    <Label htmlFor="message">Message</Label>
                    <Textarea
                      id="message"
                      name="message"
                      value={formData.message}
                      onChange={handleInputChange}
                      required
                      placeholder="Describe your issue in detail..."
                      rows={4}
                    />
                  </div>
                  <div className="flex items-center justify-between">
                    <Button
                      type="submit"
                      disabled={isSubmitting}
                      className="flex items-center space-x-2"
                    >
                      {isSubmitting ? (
                        <>
                          <div className="animate-spin h-4 w-4 border-2 border-white border-t-transparent rounded-full" />
                          <span>Sending...</span>
                        </>
                      ) : (
                        <>
                          <Send className="h-4 w-4" />
                          <span>Send Message</span>
                        </>
                      )}
                    </Button>
                    {submitStatus === 'success' && (
                      <div className="flex items-center text-green-700 text-sm">
                        <CheckCircle className="h-4 w-4 mr-1" />
                        Email sent successfully!
                      </div>
                    )}
                    {submitStatus === 'error' && (
                      <div className="flex items-center text-red-700 text-sm">
                        <AlertCircle className="h-4 w-4 mr-1" />
                        Failed to send. Please try email client.
                      </div>
                    )}
                  </div>
                </form>
          </div>
        )}
      </section>
    </div>
  )
}
